// SPDX-License-Identifier: AGPL-3.0-or-later
// End-to-end test of the web tool in headless Chromium (Playwright).
// usage: [COLOR_SCHEME=dark] [WORKERS=<text typed into the box>] node e2e.mjs <outdir> <analyses: ani,aai,pocp> <program: diamond|blast> <fasta files...>
// Serves web_tool/ on localhost, loads the files, runs, and writes every result file to <outdir>.
import fs from "fs";
import http from "http";
import path from "path";
import { fileURLToPath } from "url";

const { chromium } = await import(process.env.PLAYWRIGHT_CORE || "playwright-core");
const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const [outdir, analyses, program, ...files] = process.argv.slice(2);
const types = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".json": "application/json", ".py": "text/plain", ".svg": "image/svg+xml", ".woff2": "font/woff2" };
const server = http.createServer((req, res) => {
  const f = path.join(root, decodeURIComponent(req.url.split("?")[0]));
  if (!f.startsWith(root) || !fs.existsSync(f) || fs.statSync(f).isDirectory()) { res.writeHead(404); return res.end(); }
  res.writeHead(200, { "Content-Type": types[path.extname(f)] || "application/octet-stream" });
  fs.createReadStream(f).pipe(res);
});
await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
const port = server.address().port;

const browser = await chromium.launch(process.env.CHROMIUM ? { executablePath: process.env.CHROMIUM } : {});
const page = await browser.newPage({ viewport: { width: 1100, height: 900 }, colorScheme: process.env.COLOR_SCHEME || "light" });
page.on("pageerror", (e) => console.log("pageerror:", e.message));
await page.goto(`http://127.0.0.1:${port}/index.html`);
await page.waitForFunction(() => document.getElementById("status").textContent.startsWith("Ready"), null, { timeout: 120000 });
await page.setInputFiles("#files", files);
await page.waitForFunction((n) => window.genodist.genomes.length === n, files.length, { timeout: 120000 });
for (const a of ["ani", "aai", "pocp"]) {
  const el = page.locator(`#do-${a}`);
  if (!(await el.isDisabled())) await el.setChecked(analyses.split(",").includes(a));
}
await page.selectOption("#program", program);
if (process.env.WORKERS !== undefined) await page.fill("#workers", process.env.WORKERS);
const t0 = Date.now();
await page.click("#run");
await page.waitForFunction(() => window.genodist.done || window.genodist.error, null, { timeout: 3600000 });
const secs = (Date.now() - t0) / 1000;
const workers = await page.inputValue("#workers");
const { error, results } = await page.evaluate(() => ({ error: window.genodist.error, results: window.genodist.results }));
if (error) { console.log("ERROR:", error); process.exitCode = 1; }
fs.mkdirSync(outdir, { recursive: true });
for (const rep of Object.values(results)) for (const [name, text] of Object.entries(rep.files)) fs.writeFileSync(path.join(outdir, name), text);
await page.screenshot({ path: path.join(outdir, "page.png"), fullPage: true });
// comparison plots: one screenshot per figure, and switch the reference once
const figures = page.locator(".figure");
const nfig = await figures.count();
for (let i = 0; i < nfig; i++) {
  const cls = (await figures.nth(i).getAttribute("class")).replace("figure ", "");
  const section = await figures.nth(i).evaluate((e) => e.closest(".result").dataset.metric);
  await page.click(`#tab-${section}`);
  await figures.nth(i).screenshot({ path: path.join(outdir, `plot_${section}_${cls}.png`) });
}
// heatmap tooltip (value and coverage of both genomes) on an off-diagonal cell of each heatmap
const heatmaps = page.locator(".result .heatmap");
for (let i = 0; i < (await heatmaps.count()); i++) {
  const section = await heatmaps.nth(i).evaluate((e) => e.closest(".result").dataset.metric);
  await page.click(`#tab-${section}`);
  await heatmaps.nth(i).locator("rect.cell").nth(1).hover();
  console.log(`${section} tooltip: ${(await heatmaps.nth(i).locator(".tooltip").textContent()).replace("\n", " | ")}`);
  await heatmaps.nth(i).screenshot({ path: path.join(outdir, `heatmap_${section}_hover.png`) });
}
const svgs = await page.locator("svg.plot").count();
const refs = page.locator(".synteny select.ref");
if (await refs.count()) {
  await page.click(`#tab-${await refs.first().evaluate((e) => e.closest(".result").dataset.metric)}`);
  const options = await refs.first().locator("option").allTextContents();
  await refs.first().selectOption({ label: options[options.length - 1] });
  await page.waitForTimeout(3000);
  await page.locator(".synteny").first().screenshot({ path: path.join(outdir, "synteny_switched.png") });
}
console.log(`${files.length} files, ${analyses} (${program}), ${workers} workers: ${secs.toFixed(1)} s; results: ${Object.keys(results).join(", ")}; ${svgs} plots`);
await browser.close();
server.close();
