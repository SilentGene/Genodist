# SPDX-License-Identifier: AGPL-3.0-or-later
# AAI from reciprocal best hits (CompareM-style). Searches come from rules/proteins.smk.
from genodist.core.aai import AAI_MIN_COVERAGE, AAI_MIN_IDENTITY, aai_pair, read_aai_pair, write_aai_pair, write_aai_tables

AAI_IDENTITY = float(config.get("aai_min_identity", AAI_MIN_IDENTITY))
AAI_COVERAGE = float(config.get("aai_min_coverage", AAI_MIN_COVERAGE))
AAI_PAIRS = f"intermediate/aai/{SEARCH_PROGRAM}/pairs/{{genome1}}_vs_{{genome2}}.tsv"

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["AAI_results.tsv", "AAI_matrix.tsv", "AAI_heatmap.pdf"]


rule aai_pair:
    input:
        unpack(pair_inputs),
    output:
        AAI_PAIRS,
    params:
        identity=AAI_IDENTITY,
        coverage=AAI_COVERAGE,
        evalue=SEARCH_EVALUE,
    run:
        result = aai_pair(
            wildcards.genome1, wildcards.genome2, input.hits12, input.hits21,
            protein_count(input.prot1), protein_count(input.prot2),
            params.identity, params.coverage, params.evalue,
        )  # fmt: skip
        write_aai_pair(output[0], result)


rule aai_aggregate:
    input:
        expand(AAI_PAIRS, zip, genome1=UPAIR_G1, genome2=UPAIR_G2),
    output:
        table="AAI_results.tsv",
        matrix="AAI_matrix.tsv",
    run:
        write_aai_tables([read_aai_pair(p) for p in input], NAMES, output.table, output.matrix)


rule aai_heatmap:
    input:
        "AAI_results.tsv",
    output:
        "AAI_heatmap.pdf",
    log:
        "logs/aai/heatmap.log",
    script:
        "../scripts/heatmap.py"
