// SPDX-License-Identifier: AGPL-3.0-or-later
// GenoDist web: ANI (ANIb), AAI and POCP computed entirely in the browser.
import { renderHeatmap } from "./heatmap.js";
import { Py } from "./py.js";
import { ToolPool } from "./pool.js";

const $ = (s) => document.querySelector(s);
const NAME_RE = /^[A-Za-z0-9][A-Za-z0-9._-]*$/;
const FASTA_EXT = /\.(fna|fa|fasta|fas|fsa|ffn|faa)$/i;
const AAI_OPTS = { min_identity: 30, min_coverage: 70, max_evalue: 1e-5 }; // CLI defaults (CompareM)
const POCP_OPTS = { min_identity: 40, min_coverage: 50, max_evalue: 1e-5 }; // CLI defaults (Qin et al. 2014)
const LABELS = { ANI: "ANI (%)", AAI: "AAI (%)", POCP: "POCP (%)" };
// Absolute paths: lazily loaded biowasm tools do not start in the shared data directory
const D = "/shared/data/";

const state = { genomes: [], results: {}, running: false };
window.genodist = state; // for automated tests

const py = new Py();
let settings = null;
const pyReady = py.call("__ready__").then(async () => (settings = await py.json("settings")));

function log(msg) {
  const line = document.createElement("div");
  line.textContent = msg;
  $("#log").appendChild(line);
  $("#log").scrollTop = $("#log").scrollHeight;
}
function setStatus(msg, kind = "") {
  $("#status").textContent = msg;
  $("#status").dataset.kind = kind;
}

async function readText(file) {
  if (/\.gz$/i.test(file.name)) {
    const stream = file.stream().pipeThrough(new DecompressionStream("gzip"));
    return await new Response(stream).text();
  }
  return await file.text();
}

async function addFiles(files) {
  await pyReady;
  for (const file of files) {
    let name = file.name.replace(/\.gz$/i, "").replace(FASTA_EXT, "");
    if (!NAME_RE.test(name)) {
      const fixed = name.replace(/[^A-Za-z0-9._-]/g, "_").replace(/^[^A-Za-z0-9]+/, "");
      log(`renamed "${name}" to "${fixed}" (names may only contain letters, digits, '.', '_' and '-')`);
      name = fixed;
    }
    if (state.genomes.some((g) => g.name === name)) {
      log(`skipped ${file.name}: a genome named "${name}" is already loaded`);
      continue;
    }
    try {
      const text = await readText(file);
      const info = await py.json("inspect_fasta", text);
      state.genomes.push({ name, text, ...info });
    } catch (e) {
      log(`could not read ${file.name}: ${e.message}`);
    }
  }
  state.genomes.sort((a, b) => (a.name < b.name ? -1 : 1));
  renderInputs();
}

function renderInputs() {
  const tbody = $("#genomes tbody");
  tbody.innerHTML = "";
  for (const g of state.genomes) {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td></td><td>${g.type}</td><td class="num">${g.sequences.toLocaleString()}</td>
      <td class="num">${g.length.toLocaleString()}</td><td><button class="link" aria-label="remove">remove</button></td>`;
    tr.firstChild.textContent = g.name;
    tr.querySelector("button").onclick = () => {
      state.genomes = state.genomes.filter((x) => x !== g);
      renderInputs();
    };
    tbody.appendChild(tr);
  }
  $("#genomes").hidden = state.genomes.length === 0;
  const types = new Set(state.genomes.map((g) => g.type));
  const protein = types.has("protein");
  $("#do-ani").disabled = protein;
  if (protein) $("#do-ani").checked = false;
  $("#run").disabled = state.genomes.length < 2 || types.size > 1;
  $("#input-note").textContent =
    types.size > 1 ? "Mix of genome and protein files: load one kind only."
    : protein ? "Protein files: ANI needs genome sequences; AAI and POCP will use the proteins as given."
    : state.genomes.length ? "Genome files: proteins for AAI/POCP are predicted with Prodigal (pyrodigal)." : "";
}

// ------------------------------------------------------------- analyses ---
let progressDone = 0, progressTotal = 0;
function tick() {
  progressDone++;
  $("#progress").value = progressDone;
  $("#progress").max = progressTotal;
  setStatus(`Running: ${progressDone} / ${progressTotal} steps`);
}

async function runAni(pool, names, byName) {
  log("ANI: cutting genomes into 1020-nt fragments");
  const frag = {};
  for (const n of names) frag[n] = await py.json("fragments", byName[n].text);
  const fmt = settings.anib_outfmt;
  const jobs = [];
  for (const q of names)
    for (const r of names) {
      if (q === r) continue;
      const out = `${q}__vs__${r}.ani.tsv`;
      jobs.push(
        pool.run({
          files: { [`${r}.fna`]: byName[r].text, [`${q}.frag.fna`]: frag[q].fasta },
          steps: [
            { program: "makeblastdb", args: ["-dbtype", "nucl", "-blastdb_version", "4", "-in", D + `${r}.fna`, "-out", D + `${r}.ndb`], creates: [`${r}.ndb.nin`] },
            { program: "blastn", args: ["-query", D + `${q}.frag.fna`, "-db", D + `${r}.ndb`, ...settings.anib_blastn_args, "-outfmt", fmt, "-out", D + out], creates: [out] },
          ],
          read: [out],
        }).then(async (res) => {
          tick();
          return py.json("ani_pair", q, r, res[out], frag[q].length);
        }),
      );
    }
  return Promise.all(jobs);
}

async function runProteins(pool, names, byName, program) {
  const prot = {}, count = {};
  for (const n of names) {
    const g = byName[n];
    log(g.type === "dna" ? `predicting genes in ${n} (pyrodigal)` : `preparing proteins of ${n}`);
    prot[n] = await py.call(g.type === "dna" ? "predict_proteins" : "clean_proteins", g.text);
    count[n] = await py.call("count_proteins", prot[n]);
  }
  const fields = settings.search_outfmt.split(" ");
  const hits = Object.fromEntries(names.map((n) => [n, {}]));
  const jobs = [];
  for (const q of names)
    for (const s of names) {
      if (q === s) continue;
      const out = `${q}__vs__${s}.${program}.tsv`;
      const steps = program === "diamond"
        ? [
            { program: "diamond", args: ["makedb", "--in", D + `${s}.faa`, "--db", D + `${s}.dmnd`, "--threads", "1"], creates: [`${s}.dmnd`] },
            { program: "diamond", args: ["blastp", "--query", D + `${q}.faa`, "--db", D + `${s}.dmnd`, "--very-sensitive", "--evalue", "1e-5",
                                         "--max-target-seqs", "10", "--threads", "1", "--outfmt", "6", ...fields, "--out", D + out], creates: [out] },
          ]
        : [
            { program: "makeblastdb", args: ["-dbtype", "prot", "-blastdb_version", "4", "-in", D + `${s}.faa`, "-out", D + `${s}.pdb`], creates: [`${s}.pdb.pin`] },
            { program: "blastp", args: ["-query", D + `${q}.faa`, "-db", D + `${s}.pdb`, "-evalue", "1e-5", "-max_target_seqs", "10",
                                        "-outfmt", `6 ${fields.join(" ")}`, "-out", D + out], creates: [out] },
          ];  // prettier-ignore
      jobs.push(
        pool.run({ files: { [`${q}.faa`]: prot[q], [`${s}.faa`]: prot[s] }, steps, read: [out] }).then((res) => {
          hits[q][s] = res[out];
          tick();
        }),
      );
    }
  await Promise.all(jobs);
  const aai = [], pocp = [];
  for (let i = 0; i < names.length; i++)
    for (let j = i + 1; j < names.length; j++) {
      const [a, b] = [names[i], names[j]];
      const r = await py.json("protein_pair", a, b, hits[a][b], hits[b][a], count[a], count[b],
                              JSON.stringify(AAI_OPTS), JSON.stringify(POCP_OPTS));  // prettier-ignore
      aai.push(r.aai);
      pocp.push(r.pocp);
    }
  return { aai, pocp };
}

async function run() {
  if (state.running) return;
  state.running = true;
  $("#run").disabled = true;
  $("#results").innerHTML = "";
  state.results = {};
  const t0 = performance.now();
  try {
    await pyReady;
    const names = state.genomes.map((g) => g.name);
    const byName = Object.fromEntries(state.genomes.map((g) => [g.name, g]));
    const doAni = $("#do-ani").checked, doAai = $("#do-aai").checked, doPocp = $("#do-pocp").checked;
    if (!doAni && !doAai && !doPocp) throw new Error("select at least one analysis");
    const program = $("#program").value;
    const pairs = names.length * (names.length - 1);
    progressDone = 0;
    progressTotal = (doAni ? pairs : 0) + (doAai || doPocp ? pairs : 0);
    const workers = Number($("#workers").value);
    setStatus(`Starting ${workers} worker(s)…`);
    const pool = new ToolPool(workers);
    await pool.init();
    if (doAni) await show("ANI", names, await runAni(pool, names, byName));
    if (doAai || doPocp) {
      const { aai, pocp } = await runProteins(pool, names, byName, program);
      if (doAai) await show("AAI", names, aai);
      if (doPocp) await show("POCP", names, pocp);
    }
    const secs = (performance.now() - t0) / 1000;
    setStatus(`Done in ${secs < 60 ? secs.toFixed(0) + " s" : (secs / 60).toFixed(1) + " min"}.`, "ok");
    state.done = true;
  } catch (e) {
    setStatus(`Error: ${e.message}`, "error");
    log(`error: ${e.stack || e.message}`);
    state.error = e.message;
  } finally {
    state.running = false;
    $("#run").disabled = false;
  }
}

async function show(metric, names, pairs) {
  const rep = await py.json("report", metric, JSON.stringify(names), JSON.stringify(pairs));
  state.results[metric] = rep;
  const sec = document.createElement("section");
  sec.className = "result";
  sec.innerHTML = `<h2>${metric}</h2><p class="note"></p><div class="heatmap"></div><div class="downloads"></div>`;
  sec.querySelector(".note").textContent = {
    ANI: "ANIb (Goris et al. 2007; blastn of 1020-nt fragments). Directional: rows are the query genome.",
    AAI: `Reciprocal best hits (CompareM): identity ≥ ${AAI_OPTS.min_identity}%, query coverage ≥ ${AAI_OPTS.min_coverage}%, e-value ≤ 1e-5.`,
    POCP: "Qin et al. 2014: conserved proteins with e-value < 1e-5, identity > 40%, alignment > 50% of the query. ~50% suggests a genus boundary.",
  }[metric] + (rep.missing ? ` ${rep.missing} pairs were not estimated (NA).` : "");
  $("#results").appendChild(sec);
  renderHeatmap(sec.querySelector(".heatmap"), { ...rep, label: LABELS[metric], query: metric === "ANI" ? "query" : null });
  const dl = sec.querySelector(".downloads");
  for (const [name, text] of Object.entries(rep.files)) {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([text], { type: "text/plain" }));
    a.download = name;
    a.textContent = name;
    dl.appendChild(a);
  }
}

// ------------------------------------------------------------------ UI ---
const cores = navigator.hardwareConcurrency || 2;
$("#workers").value = String(Math.max(1, Math.min(4, cores - 1)));
$("#workers").max = String(Math.max(1, cores));
$("#files").addEventListener("change", (e) => addFiles([...e.target.files]).then(() => (e.target.value = "")));
const drop = $("#drop");
drop.addEventListener("dragover", (e) => { e.preventDefault(); drop.classList.add("over"); });
drop.addEventListener("dragleave", () => drop.classList.remove("over"));
drop.addEventListener("drop", (e) => { e.preventDefault(); drop.classList.remove("over"); addFiles([...e.dataTransfer.files]); });
$("#run").addEventListener("click", run);
setStatus("Loading Python (Pyodide)…");
pyReady.then(() => setStatus("Ready. Add 2 or more FASTA files.")).catch((e) => setStatus(`Could not load Pyodide: ${e.message}`, "error"));
