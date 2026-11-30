# SPDX-License-Identifier: AGPL-3.0-or-later
# AAI from reciprocal best hits (CompareM-style) with blastp or diamond.
from genodist.core.aai import (
    AAI_MAX_EVALUE,
    AAI_MIN_COVERAGE,
    AAI_MIN_IDENTITY,
    SEARCH_OUTFMT_FIELDS,
    aai_pair,
    read_aai_pair,
    write_aai_pair,
    write_aai_tables,
)
from genodist.core.fasta import count_sequences, prepare_proteins

AAI_PROGRAM = config.get("aai_program", "blast")
if AAI_PROGRAM not in ("blast", "diamond"):
    raise ValueError(f"config['aai_program'] must be 'blast' or 'diamond', got {AAI_PROGRAM!r}")
AAI_EVALUE = float(config.get("aai_evalue", AAI_MAX_EVALUE))
AAI_IDENTITY = float(config.get("aai_min_identity", AAI_MIN_IDENTITY))
AAI_COVERAGE = float(config.get("aai_min_coverage", AAI_MIN_COVERAGE))
DIAMOND_SENSITIVITY = config.get("diamond_sensitivity", "very-sensitive")
# Up to this many targets per query are kept, so the best hit (by bitscore) is found reliably
SEARCH_MAX_TARGETS = 10

BLASTP_DB_EXT = (".pdb", ".phr", ".pin", ".pot", ".psq", ".ptf", ".pto")
SEARCH_DIR = f"intermediate/aai/{AAI_PROGRAM}"
# Unordered pairs: AAI is symmetric
UPAIR_G1 = [a for a, b in PAIRS if a < b]
UPAIR_G2 = [b for a, b in PAIRS if a < b]

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["AAI_results.tsv", "AAI_matrix.tsv", "AAI_heatmap.pdf"]


if INPUT_TYPE == "dna":

    rule aai_prodigal:
        input:
            input_fasta,
        output:
            faa="intermediate/aai/prodigal/{genome}.faa",
            ffn="intermediate/aai/prodigal/{genome}.ffn",
            gff="intermediate/aai/prodigal/{genome}.gff",
        log:
            "logs/aai/prodigal/{genome}.log",
        shell:
            "prodigal -i {input} -a {output.faa} -d {output.ffn} -o {output.gff} -f gff -q > {log} 2>&1"


def protein_fasta(wildcards):
    if INPUT_TYPE == "protein":
        return GENOMES[wildcards.genome]
    return f"intermediate/aai/prodigal/{wildcards.genome}.faa"


rule aai_prepare_proteins:
    input:
        protein_fasta,
    output:
        "intermediate/aai/proteins/{genome}.faa",
    log:
        "logs/aai/prepare_proteins/{genome}.log",
    run:
        n = prepare_proteins(input[0], output[0])
        with open(log[0], "w") as fh:
            print(f"{n} proteins", file=fh)
        if n == 0:
            raise ValueError(f"No protein sequences in {input[0]}")


if AAI_PROGRAM == "blast":

    rule aai_makeblastdb:
        input:
            "intermediate/aai/proteins/{genome}.faa",
        output:
            multiext(f"{SEARCH_DIR}/db/{{genome}}", *BLASTP_DB_EXT),
        params:
            db=f"{SEARCH_DIR}/db/{{genome}}",
        log:
            "logs/aai/makeblastdb/{genome}.log",
        shell:
            "makeblastdb -dbtype prot -in {input} -out {params.db} > {log} 2>&1"

    rule aai_search:
        input:
            query="intermediate/aai/proteins/{genome1}.faa",
            db=multiext(f"{SEARCH_DIR}/db/{{genome2}}", *BLASTP_DB_EXT),
        output:
            f"{SEARCH_DIR}/hits/{{genome1}}_vs_{{genome2}}.tsv",
        params:
            db=f"{SEARCH_DIR}/db/{{genome2}}",
            evalue=AAI_EVALUE,
            max_targets=SEARCH_MAX_TARGETS,
            outfmt=SEARCH_OUTFMT_FIELDS,
        log:
            "logs/aai/blastp/{genome1}_vs_{genome2}.log",
        threads: 2
        shell:
            "blastp -query {input.query} -db {params.db} -evalue {params.evalue}"
            " -max_target_seqs {params.max_targets} -outfmt '6 {params.outfmt}'"
            " -num_threads {threads} -out {output} > {log} 2>&1"

else:  # diamond

    rule aai_diamond_makedb:
        input:
            "intermediate/aai/proteins/{genome}.faa",
        output:
            f"{SEARCH_DIR}/db/{{genome}}.dmnd",
        log:
            "logs/aai/diamond_makedb/{genome}.log",
        shell:
            "diamond makedb --in {input} --db {output} --threads 1 > {log} 2>&1"

    rule aai_search:
        input:
            query="intermediate/aai/proteins/{genome1}.faa",
            db=f"{SEARCH_DIR}/db/{{genome2}}.dmnd",
        output:
            f"{SEARCH_DIR}/hits/{{genome1}}_vs_{{genome2}}.tsv",
        params:
            evalue=AAI_EVALUE,
            max_targets=SEARCH_MAX_TARGETS,
            outfmt=SEARCH_OUTFMT_FIELDS,
            sensitivity="" if DIAMOND_SENSITIVITY == "default" else f"--{DIAMOND_SENSITIVITY}",
        log:
            "logs/aai/diamond/{genome1}_vs_{genome2}.log",
        threads: 2
        shell:
            "diamond blastp --query {input.query} --db {input.db} {params.sensitivity}"
            " --evalue {params.evalue} --max-target-seqs {params.max_targets}"
            " --outfmt 6 {params.outfmt} --threads {threads} --out {output} > {log} 2>&1"


rule aai_pair:
    input:
        hits12=f"{SEARCH_DIR}/hits/{{genome1}}_vs_{{genome2}}.tsv",
        hits21=f"{SEARCH_DIR}/hits/{{genome2}}_vs_{{genome1}}.tsv",
        prot1="intermediate/aai/proteins/{genome1}.faa",
        prot2="intermediate/aai/proteins/{genome2}.faa",
    output:
        f"{SEARCH_DIR}/pairs/{{genome1}}_vs_{{genome2}}.tsv",
    params:
        identity=AAI_IDENTITY,
        coverage=AAI_COVERAGE,
        evalue=AAI_EVALUE,
    run:
        result = aai_pair(
            wildcards.genome1, wildcards.genome2, input.hits12, input.hits21,
            count_sequences(input.prot1), count_sequences(input.prot2),
            params.identity, params.coverage, params.evalue,
        )  # fmt: skip
        write_aai_pair(output[0], result)


rule aai_aggregate:
    input:
        expand(f"{SEARCH_DIR}/pairs/{{genome1}}_vs_{{genome2}}.tsv", zip, genome1=UPAIR_G1, genome2=UPAIR_G2),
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
