# SPDX-License-Identifier: AGPL-3.0-or-later
# POCP (Qin et al. 2014). Searches come from rules/proteins.smk.
from genodist.core.pocp import (
    POCP_MAX_EVALUE,
    POCP_MIN_COVERAGE,
    POCP_MIN_IDENTITY,
    pocp_pair,
    read_pocp_pair,
    write_pocp_pair,
    write_pocp_tables,
)

POCP_IDENTITY = float(config.get("pocp_min_identity", POCP_MIN_IDENTITY))
POCP_COVERAGE = float(config.get("pocp_min_coverage", POCP_MIN_COVERAGE))
POCP_EVALUE = float(config.get("pocp_max_evalue", POCP_MAX_EVALUE))
POCP_PAIRS = f"intermediate/pocp/{SEARCH_PROGRAM}/pairs/{{genome1}}_vs_{{genome2}}.tsv"

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["POCP_results.tsv", "POCP_matrix.tsv", "POCP_heatmap.pdf"]


rule pocp_pair:
    input:
        unpack(pair_inputs),
    output:
        POCP_PAIRS,
    params:
        identity=POCP_IDENTITY,
        coverage=POCP_COVERAGE,
        evalue=POCP_EVALUE,
    run:
        result = pocp_pair(
            wildcards.genome1, wildcards.genome2, input.hits12, input.hits21,
            protein_count(input.prot1), protein_count(input.prot2),
            params.evalue, params.identity, params.coverage,
        )  # fmt: skip
        write_pocp_pair(output[0], result)


rule pocp_aggregate:
    input:
        expand(POCP_PAIRS, zip, genome1=UPAIR_G1, genome2=UPAIR_G2),
    output:
        table="POCP_results.tsv",
        matrix="POCP_matrix.tsv",
    run:
        write_pocp_tables([read_pocp_pair(p) for p in input], NAMES, output.table, output.matrix)


rule pocp_heatmap:
    input:
        "POCP_results.tsv",
    output:
        "POCP_heatmap.pdf",
    log:
        "logs/pocp/heatmap.log",
    script:
        "../scripts/heatmap.py"
