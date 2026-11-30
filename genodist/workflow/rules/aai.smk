# SPDX-License-Identifier: AGPL-3.0-or-later
# AAI by reciprocal best blastp hits (to be revised in PLAN phase 3).
from genodist.core.aai import aai_from_blast_pair
from genodist.core.fasta import rename_fasta_headers

BLASTP_DB_EXT = (".pdb", ".phr", ".pin", ".pot", ".psq", ".ptf", ".pto")


# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["AAI_results.tsv", "AAI_heatmap.pdf"]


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


rule aai_rename_headers:
    input:
        protein_fasta,
    output:
        "intermediate/aai/proteins/{genome}.faa",
    log:
        "logs/aai/rename_headers/{genome}.log",
    run:
        n = rename_fasta_headers(input[0], output[0])
        with open(log[0], "w") as fh:
            print(f"{n} sequences renamed", file=fh)


rule aai_makeblastdb:
    input:
        "intermediate/aai/proteins/{genome}.faa",
    output:
        multiext("intermediate/aai/blastdb/{genome}", *BLASTP_DB_EXT),
    params:
        db="intermediate/aai/blastdb/{genome}",
    log:
        "logs/aai/makeblastdb/{genome}.log",
    shell:
        "makeblastdb -dbtype prot -in {input} -out {params.db} > {log} 2>&1"


rule aai_blastp:
    input:
        query="intermediate/aai/proteins/{genome1}.faa",
        db=multiext("intermediate/aai/blastdb/{genome2}", *BLASTP_DB_EXT),
    output:
        "intermediate/aai/blastp/{genome1}_vs_{genome2}.tsv",
    params:
        db="intermediate/aai/blastdb/{genome2}",
        evalue=1e-5,
    log:
        "logs/aai/blastp/{genome1}_vs_{genome2}.log",
    threads: 4
    shell:
        "blastp -query {input.query} -db {params.db} -evalue {params.evalue}"
        " -outfmt '6 qseqid sseqid pident length qlen slen'"
        " -out {output} -num_threads {threads} -max_target_seqs 1 > {log} 2>&1"


rule aai_calculate:
    input:
        blast1="intermediate/aai/blastp/{genome1}_vs_{genome2}.tsv",
        blast2="intermediate/aai/blastp/{genome2}_vs_{genome1}.tsv",
    output:
        "intermediate/aai/pairs/{genome1}_vs_{genome2}.tsv",
    params:
        identity=30,
        coverage=70,
    run:
        r = aai_from_blast_pair(input.blast1, input.blast2, params.identity, params.coverage)
        with open(output[0], "w") as f:
            f.write(
                f"{wildcards.genome1}\t{wildcards.genome2}\t{r['aai']:.2f}\t{r['std_dev']:.2f}\t"
                f"{r['hit_count']}\t{r['query_count']}\t{r['hit_percentage']:.2f}\n"
            )


rule aai_aggregate:
    input:
        expand("intermediate/aai/pairs/{genome1}_vs_{genome2}.tsv", zip, genome1=PAIR_G1, genome2=PAIR_G2),
    output:
        "AAI_results.tsv",
    run:
        with open(output[0], "w") as out:
            out.write("genome1\tgenome2\tAAI\tstdev\tbidirectional_hits\tquery_count\thit_percentage\n")
            for path in input:
                with open(path) as fh:
                    out.write(fh.read())


rule aai_heatmap:
    input:
        "AAI_results.tsv",
    output:
        "AAI_heatmap.pdf",
    log:
        "logs/aai/heatmap.log",
    script:
        "../scripts/heatmap.py"
