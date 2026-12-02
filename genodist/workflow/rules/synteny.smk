# SPDX-License-Identifier: AGPL-3.0-or-later
# Comparison plots for the ANI, AAI and POCP modules.
#   always:  <METRIC>_scatter.{pdf,png}, and <METRIC>_clusters.tsv for ANI (95 %) and POCP (50 %)
#   small genome sets (or with a reference genome), in plots/<METRIC>/:
#            dot plots, identity profiles along each reference (ANI only) and a linear synteny plot.
# Alignments: ANIb fragment hits (reused), minimap2 for skani runs, reciprocal best hits for AAI/POCP.
from genodist.core.aai import AAI_MIN_COVERAGE, AAI_MIN_IDENTITY, best_hits, reciprocal_best_hits
from genodist.core.synteny import (
    ANI_BLOCK_GAP,
    CLUSTER_THRESHOLDS,
    GENE_BLOCK_GAP,
    anib_segments,
    gene_contigs,
    linear_tracks,
    module_plan,
    paf_segments,
    plot_outputs,
    prodigal_genes,
    rbh_segments,
    read_contigs,
    read_contigs_table,
    read_genes,
    summary_outputs,
    threshold_clusters,
    write_clusters,
    write_contigs,
    write_genes,
    write_segments,
)
from genodist.core.tree import read_matrix

METRIC = MODE.upper()
SYNTENY_REFERENCE = config.get("synteny_reference") or None
SYNTENY_PLAN = module_plan(MODE, INPUT_TYPE, GENOMES, config.get("synteny", "auto"), SYNTENY_REFERENCE)
PLOT_DIR = f"plots/{METRIC}"
SYNTENY_CONTIGS = "intermediate/synteny/contigs/{genome}.tsv"
if MODE == "ani":
    SYNTENY_SOURCE = "minimap2" if ANI_METHOD == "skani" else "anib"
    SYNTENY_LABEL = "minimap2 alignments" if ANI_METHOD == "skani" else "ANIb fragments (1020 nt)"
else:
    SYNTENY_SOURCE = f"genes_{SEARCH_PROGRAM}"
    SYNTENY_LABEL = "reciprocal best hits (genes)"
SYNTENY_SEGMENTS = f"intermediate/synteny/{SYNTENY_SOURCE}/{{query}}_vs_{{ref}}.tsv"
SYNTENY_TRACKS = f"intermediate/synteny/{METRIC}_tracks.txt"

FINAL_OUTPUTS = FINAL_OUTPUTS + summary_outputs(METRIC) + plot_outputs(METRIC, SYNTENY_PLAN)


wildcard_constraints:
    query=_name_re,
    ref=_name_re,


def contigs_of(name):
    return SYNTENY_CONTIGS.format(genome=name)


def segments_of(query, ref):
    return SYNTENY_SEGMENTS.format(query=query, ref=ref)


# ------------------------------------------------------------- summaries ---
rule synteny_scatter:
    input:
        f"{METRIC}_results.tsv",
    output:
        pdf=f"{METRIC}_scatter.pdf",
        png=f"{METRIC}_scatter.png",
    params:
        metric=METRIC,
    log:
        f"logs/synteny/{METRIC}_scatter.log",
    script:
        "../scripts/scatter.py"


if METRIC in CLUSTER_THRESHOLDS:

    rule synteny_clusters:
        input:
            f"{METRIC}_matrix.tsv",
        output:
            f"{METRIC}_clusters.tsv",
        params:
            threshold=CLUSTER_THRESHOLDS[METRIC],
        log:
            f"logs/synteny/{METRIC}_clusters.log",
        run:
            names, values = read_matrix(input[0])
            clusters = threshold_clusters(names, values, params.threshold)
            write_clusters(output[0], names, clusters, METRIC, params.threshold)
            with open(log[0], "w") as fh:
                print(f"{max(clusters)} clusters of {len(names)} genomes at {params.threshold:g}%", file=fh)


# ---------------------------------------------------------- coordinates ---
if MODE != "ani":

    rule synteny_genes:
        input:
            protein_fasta,
        output:
            "intermediate/synteny/genes/{genome}.tsv",
        log:
            "logs/synteny/genes/{genome}.log",
        run:
            genes = prodigal_genes(input[0])
            if genes is None:
                raise ValueError(f"{input[0]}: protein headers have no Prodigal-style coordinates")
            write_genes(output[0], genes)
            with open(log[0], "w") as fh:
                print(f"{len(genes)} genes", file=fh)


rule synteny_contigs:
    input:
        (lambda wc: GENOMES[wc.genome]) if INPUT_TYPE == "dna" else "intermediate/synteny/genes/{genome}.tsv",
    output:
        SYNTENY_CONTIGS,
    log:
        "logs/synteny/contigs/{genome}.log",
    run:
        contigs = read_contigs(input[0]) if INPUT_TYPE == "dna" else gene_contigs(read_genes(input[0]))
        write_contigs(output[0], contigs)
        with open(log[0], "w") as fh:
            print(f"{len(contigs)} sequences", file=fh)


# ------------------------------------------------------------- segments ---
if SYNTENY_SOURCE == "anib":

    rule synteny_segments:
        input:
            blast="intermediate/ani/blastn/{query}_vs_{ref}.tsv",
            qc=lambda wc: contigs_of(wc.query),
            rc=lambda wc: contigs_of(wc.ref),
        output:
            SYNTENY_SEGMENTS,
        log:
            "logs/synteny/segments/{query}_vs_{ref}.log",
        run:
            segs = anib_segments(input.blast, read_contigs_table(input.qc), read_contigs_table(input.rc))
            write_segments(output[0], segs)
            with open(log[0], "w") as fh:
                print(f"{len(segs)} fragments", file=fh)

elif SYNTENY_SOURCE == "minimap2":

    rule synteny_minimap2:
        input:
            query=lambda wc: GENOMES[wc.query],
            ref=lambda wc: GENOMES[wc.ref],
        output:
            "intermediate/synteny/minimap2/{query}_vs_{ref}.paf",
        log:
            "logs/synteny/minimap2/{query}_vs_{ref}.log",
        threads: 2
        shell:
            "minimap2 -x asm20 -c --secondary=no -t {threads} {input.ref} {input.query} > {output} 2> {log}"

    rule synteny_segments:
        input:
            "intermediate/synteny/minimap2/{query}_vs_{ref}.paf",
        output:
            SYNTENY_SEGMENTS,
        log:
            "logs/synteny/segments/{query}_vs_{ref}.log",
        run:
            segs = paf_segments(input[0])
            write_segments(output[0], segs)
            with open(log[0], "w") as fh:
                print(f"{len(segs)} alignments", file=fh)

else:  # genes (AAI / POCP)

    rule synteny_segments:
        input:
            hits_qr=lambda wc: SEARCH_HITS.format(genome1=wc.query, genome2=wc.ref),
            hits_rq=lambda wc: SEARCH_HITS.format(genome1=wc.ref, genome2=wc.query),
            genes_q="intermediate/synteny/genes/{query}.tsv",
            genes_r="intermediate/synteny/genes/{ref}.tsv",
        output:
            SYNTENY_SEGMENTS,
        params:
            # orthologs as defined for AAI (CompareM), also in POCP runs
            identity=float(config.get("aai_min_identity", AAI_MIN_IDENTITY)),
            coverage=float(config.get("aai_min_coverage", AAI_MIN_COVERAGE)),
            evalue=SEARCH_EVALUE,
        log:
            "logs/synteny/segments/{query}_vs_{ref}.log",
        run:
            # same orientation as AAI (genome1 < genome2): with tied bitscores the first genome's
            # choice wins, so the other orientation could differ by a pair from AAI_results.tsv
            first, second = (input.hits_qr, input.hits_rq) if wildcards.query < wildcards.ref else (input.hits_rq, input.hits_qr)
            rbh = reciprocal_best_hits(
                best_hits(first, params.identity, params.coverage, params.evalue),
                best_hits(second, params.identity, params.coverage, params.evalue),
            )
            if wildcards.query > wildcards.ref:
                rbh = [(q, r, identity) for r, q, identity in rbh]
            segs = rbh_segments(rbh, read_genes(input.genes_q), read_genes(input.genes_r))
            write_segments(output[0], segs)
            with open(log[0], "w") as fh:
                print(f"{len(segs)} reciprocal best hits", file=fh)


# ---------------------------------------------------------------- plots ---
rule synteny_dotplot:
    input:
        segments=SYNTENY_SEGMENTS,
        qc=lambda wc: contigs_of(wc.query),
        rc=lambda wc: contigs_of(wc.ref),
        results=f"{METRIC}_results.tsv",  # coverage of both genomes, as used for the metric
    output:
        pdf=f"{PLOT_DIR}/dotplot/{{query}}_vs_{{ref}}.pdf",
        png=f"{PLOT_DIR}/dotplot/{{query}}_vs_{{ref}}.png",
    params:
        label=SYNTENY_LABEL,
        metric=METRIC,
    log:
        f"logs/synteny/{METRIC}_dotplot/{{query}}_vs_{{ref}}.log",
    script:
        "../scripts/dotplot.py"


rule synteny_profile:
    input:
        segments=lambda wc: [segments_of(q, wc.ref) for q in NAMES if q != wc.ref],
        rc=lambda wc: contigs_of(wc.ref),
    output:
        pdf=f"{PLOT_DIR}/profile/{{ref}}.pdf",
        png=f"{PLOT_DIR}/profile/{{ref}}.png",
    params:
        queries=lambda wc: [q for q in NAMES if q != wc.ref],
    log:
        f"logs/synteny/{METRIC}_profile/{{ref}}.log",
    script:
        "../scripts/profile.py"


checkpoint synteny_tracks:
    input:
        f"{METRIC}_matrix.tsv",
    output:
        SYNTENY_TRACKS,
    params:
        reference=SYNTENY_PLAN.reference,
    log:
        f"logs/synteny/{METRIC}_tracks.log",
    run:
        names, values = read_matrix(input[0])
        tracks = linear_tracks(names, values, params.reference)
        with open(output[0], "w") as fh:
            fh.write("\n".join(tracks) + "\n")
        with open(log[0], "w") as fh:
            print(f"linear plot of {len(tracks)} genomes, top to bottom: {', '.join(tracks)}", file=fh)


def linear_inputs(wildcards):
    with open(checkpoints.synteny_tracks.get().output[0]) as fh:
        tracks = [line.strip() for line in fh if line.strip()]
    return {
        "tracks": SYNTENY_TRACKS,
        # segments[i]: query = tracks[i + 1] (lower), reference = tracks[i] (upper)
        "segments": [segments_of(tracks[i + 1], tracks[i]) for i in range(len(tracks) - 1)],
        "contigs": [contigs_of(t) for t in tracks],
    }


rule synteny_linear:
    input:
        unpack(linear_inputs),
    output:
        pdf=f"{PLOT_DIR}/linear.pdf",
        png=f"{PLOT_DIR}/linear.png",
    params:
        metric=METRIC,
        label=SYNTENY_LABEL,
        max_gap=ANI_BLOCK_GAP if MODE == "ani" else GENE_BLOCK_GAP,
    log:
        f"logs/synteny/{METRIC}_linear.log",
    script:
        "../scripts/linear.py"
