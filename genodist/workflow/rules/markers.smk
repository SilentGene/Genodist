# SPDX-License-Identifier: AGPL-3.0-or-later
# Marker-gene phylogenomics (GTDB bac120/ar53, UBCG, COG27): hmmsearch -> best hit per marker
# -> hmmalign (match columns) -> concatenation -> IQ-TREE / FastTree; pairwise identities of the
# concatenated alignment are reported through rules/report.smk. Proteins come from proteins.smk.
import json
import subprocess

from genodist.core.fasta import read_fasta
from genodist.core.marker_sets import MARKER_SETS, MULTI_COPY_POLICY, SET_METRIC, SOURCES
from genodist.core.markers import (
    alignment_identities,
    assign_markers,
    concatenate,
    hmm_length,
    match_columns,
    resolve_multi_copy,
)
from genodist.core.tables import fmt, write_matrix
from genodist.core.tree import output_files
from genodist.download import iter_hmm_records

MARKER_SET = config.get("marker_set", "bac120")
if MARKER_SET not in MARKER_SETS:
    raise ValueError(f"config['marker_set'] must be one of {sorted(MARKER_SETS)}, got {MARKER_SET!r}")
MARKER_DB = config["marker_db"]
MIN_COMPLETENESS = float(config.get("min_completeness", 50))
TREE_PROGRAM = config.get("tree_program", "iqtree")
METRIC = SET_METRIC[MARKER_SET]
MULTI_COPY = MULTI_COPY_POLICY[MARKER_SET]
MARKERS = MARKER_SETS[MARKER_SET]
MARKER_IDS = [m.id for m in MARKERS]
MARKER_SOURCES = sorted({m.source for m in MARKERS})
MDIR = f"intermediate/markers/{MARKER_SET}"
MIN_GENOMES = 3

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = output_files(METRIC) + [
    f"{METRIC}_summary.tsv",
    f"{METRIC}_markers.tsv",
    f"{METRIC}_alignment.faa",
    f"{METRIC}_{TREE_PROGRAM}.nwk",
]


rule markers_hmmsearch:
    input:
        faa="intermediate/proteins/{genome}.faa",
        hmm=f"{MARKER_DB}/{{source}}.hmm",
    output:
        "intermediate/markers/hmmsearch/{genome}.{source}.tbl",
    params:
        cutoff=lambda wc: " ".join(SOURCES[wc.source]),
    log:
        "logs/markers/hmmsearch/{genome}.{source}.log",
    wildcard_constraints:
        source="|".join(SOURCES),
    shell:
        "hmmsearch {params.cutoff} --noali --notextw --cpu 1 --tblout {output} -o /dev/null "
        "{input.hmm} {input.faa} > {log} 2>&1"


rule markers_genome_hits:
    input:
        tbl=lambda wc: [f"intermediate/markers/hmmsearch/{wc.genome}.{s}.tbl" for s in MARKER_SOURCES],
        faa="intermediate/proteins/{genome}.faa",
    output:
        f"{MDIR}/hits/{{genome}}.json",
    run:
        hits = assign_markers(list(input.tbl), MARKER_IDS)
        proteins = {h.split()[0]: s for h, s in read_fasta(input.faa)}
        kept, dropped = resolve_multi_copy(hits, proteins, MULTI_COPY)
        record = {
            "copies": {m: h.copies for m, h in hits.items()},
            "dropped_multi_copy": dropped,
            "hits": {
                m: {"protein": h.protein, "score": h.score, "evalue": h.evalue, "sequence": proteins[h.protein]}
                for m, h in kept.items()
            },
        }
        with open(output[0], "w") as fh:
            json.dump(record, fh)


rule markers_collect:
    input:
        expand(f"{MDIR}/hits/{{genome}}.json", genome=NAMES),
    output:
        fasta=expand(f"{MDIR}/sequences/{{marker}}.faa", marker=MARKER_IDS),
        table=f"{METRIC}_markers.tsv",
    run:
        records = {}
        for name, path in zip(NAMES, input):
            with open(path) as fh:
                records[name] = json.load(fh)
        for marker, out in zip(MARKER_IDS, output.fasta):
            with open(out, "w") as fh:
                for name in NAMES:
                    if marker in records[name]["hits"]:
                        fh.write(f">{name}\n{records[name]['hits'][marker]['sequence']}\n")
        with open(output.table, "w") as fh:
            # copy number of every marker; "*" marks multi-copy markers treated as missing (GTDB policy)
            fh.write("genome\t" + "\t".join(MARKER_IDS) + "\n")
            for name in NAMES:
                rec = records[name]
                cells = [
                    f"{rec['copies'].get(m, 0)}{'*' if m in rec['dropped_multi_copy'] else ''}" for m in MARKER_IDS
                ]
                fh.write(name + "\t" + "\t".join(cells) + "\n")


rule markers_model:
    input:
        lambda wc: f"{MARKER_DB}/{next(m.source for m in MARKERS if m.id == wc.marker)}.hmm",
    output:
        f"{MDIR}/models/{{marker}}.hmm",
    run:
        with open(input[0]) as fh:
            text = next((t for acc, t in iter_hmm_records(fh) if acc == wildcards.marker), None)
        if text is None:
            raise ValueError(f"model {wildcards.marker} not found in {input[0]}; rebuild with `genodist download markers`")
        with open(output[0], "w") as fh:
            fh.write(text)


rule markers_hmmalign:
    input:
        fasta=f"{MDIR}/sequences/{{marker}}.faa",
        hmm=f"{MDIR}/models/{{marker}}.hmm",
    output:
        f"{MDIR}/aligned/{{marker}}.a2m",
    log:
        "logs/markers/hmmalign/{marker}.log",
    run:
        if not any(line.startswith(">") for line in open(input.fasta)):
            open(output[0], "w").close()  # marker found in no genome
        else:
            with open(output[0], "w") as out, open(log[0], "w") as err:
                subprocess.run(
                    ["hmmalign", "--outformat", "A2M", input.hmm, input.fasta], stdout=out, stderr=err, check=True
                )


rule markers_concatenate:
    input:
        a2m=expand(f"{MDIR}/aligned/{{marker}}.a2m", marker=MARKER_IDS),
        hmm=expand(f"{MDIR}/models/{{marker}}.hmm", marker=MARKER_IDS),
        table=f"{METRIC}_markers.tsv",
    output:
        alignment=f"{METRIC}_alignment.faa",
        summary=f"{METRIC}_summary.tsv",
    params:
        min_completeness=MIN_COMPLETENESS,
    log:
        "logs/markers/concatenate.log",
    run:
        per_marker = [(hmm_length(open(h).read()), match_columns(a)) for a, h in zip(input.a2m, input.hmm)]
        aln, present = concatenate(per_marker, NAMES)
        multi, dropped = {}, {}
        with open(input.table) as fh:
            next(fh)
            for line in fh:
                name, *counts = line.rstrip("\n").split("\t")
                multi[name] = sum(int(c.rstrip("*")) > 1 for c in counts)
                dropped[name] = sum(c.endswith("*") for c in counts)
        used = []
        with open(output.summary, "w") as fh:
            fh.write(
                "genome\tmarkers_found\tmarkers_total\tcompleteness\tmulti_copy_markers\tmulti_copy_excluded\tstatus\n"
            )
            for name in NAMES:
                pct = 100.0 * present[name] / len(MARKER_IDS)
                ok = pct >= params.min_completeness
                status = "used" if ok else f"excluded: completeness < {params.min_completeness:g}%"
                if ok:
                    used.append(name)
                fh.write(f"{name}\t{present[name]}\t{len(MARKER_IDS)}\t{pct:.1f}\t{multi[name]}\t{dropped[name]}\t{status}\n")
        with open(output.alignment, "w") as fh:
            for name in used:
                fh.write(f">{name}\n{aln[name]}\n")
        with open(log[0], "w") as fh:
            print(f"{len(used)} genomes used; alignment length {len(next(iter(aln.values())))}", file=fh)
        if len(used) < MIN_GENOMES:
            raise ValueError(f"Only {len(used)} genome(s) pass the marker completeness filter (need >= {MIN_GENOMES}); see {output.summary}")


if TREE_PROGRAM == "iqtree":

    rule markers_tree:
        input:
            f"{METRIC}_alignment.faa",
        output:
            f"{METRIC}_iqtree.nwk",
        params:
            prefix=f"{MDIR}/iqtree/{METRIC}",
        log:
            "logs/markers/iqtree.log",
        threads: max(1, min(8, workflow.cores))
        shell:
            # ModelFinder restricted to common empirical protein models; UFBoot needs >= 4 sequences
            "mkdir -p $(dirname {params.prefix}) && "
            'n=$(grep -c ">" {input}); boot=""; [ "$n" -ge 4 ] && boot="-B 1000"; '
            "iqtree -s {input} -st AA -m MFP -mset LG,WAG,JTT $boot -T {threads} --seed 12345 "
            "--prefix {params.prefix} -redo > {log} 2>&1 && cp {params.prefix}.treefile {output}"

else:

    rule markers_tree:
        input:
            f"{METRIC}_alignment.faa",
        output:
            f"{METRIC}_fasttree.nwk",
        log:
            "logs/markers/fasttree.log",
        shell:
            "FastTree -lg -gamma {input} > {output} 2> {log}"


rule markers_identity:
    input:
        f"{METRIC}_alignment.faa",
    output:
        table=f"{METRIC}_results.tsv",
        matrix=f"{METRIC}_matrix.tsv",
    run:
        aln = {h.split()[0]: s for h, s in read_fasta(input[0])}
        pairs = alignment_identities(aln)
        names = list(aln)
        values, cols = {}, {}
        for a, b, ident, n in pairs:
            values[(a, b)] = values[(b, a)] = ident
            cols[(a, b)] = cols[(b, a)] = n
        with open(output.table, "w") as fh:
            fh.write("genome1\tgenome2\tidentity\tcompared_columns\n")
            for a in names:
                for b in names:
                    if a != b:
                        fh.write(f"{a}\t{b}\t{fmt(values[(a, b)], 4)}\t{cols[(a, b)]}\n")
        write_matrix(values, names, output.matrix)
