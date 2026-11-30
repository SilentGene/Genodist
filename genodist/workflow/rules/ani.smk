# SPDX-License-Identifier: AGPL-3.0-or-later
# ANI by blastn of genome fragments (algorithm to be replaced by standard ANIb in PLAN phase 2).
from genodist.core.ani import cal_ani, write_value
from genodist.core.fasta import split_genome

BLASTN_DB_EXT = (".ndb", ".nhr", ".nin", ".not", ".nsq", ".ntf", ".nto")


# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["ANI_results.tsv", "ANI_heatmap.pdf"]


rule ani_makeblastdb:
    input:
        input_fasta,
    output:
        multiext("intermediate/ani/blastdb/{genome}", *BLASTN_DB_EXT),
    params:
        db="intermediate/ani/blastdb/{genome}",
    log:
        "logs/ani/makeblastdb/{genome}.log",
    shell:
        "makeblastdb -dbtype nucl -in {input} -out {params.db} -blastdb_version 5 -parse_seqids > {log} 2>&1"


rule ani_split_genome:
    input:
        input_fasta,
    output:
        "intermediate/ani/fragments/{genome}.fna",
    params:
        chop_len=1000,
        min_len=700,
        step=200,
    log:
        "logs/ani/split_genome/{genome}.log",
    run:
        n = split_genome(input[0], output[0], params.chop_len, params.min_len, params.step)
        with open(log[0], "w") as fh:
            print(f"{n} fragments written", file=fh)


rule ani_blastn:
    input:
        query="intermediate/ani/fragments/{genome1}.fna",
        db=multiext("intermediate/ani/blastdb/{genome2}", *BLASTN_DB_EXT),
    output:
        "intermediate/ani/blastn/{genome1}_vs_{genome2}.tsv",
    params:
        db="intermediate/ani/blastdb/{genome2}",
        cut_id=70,
        evalue=1e-15,
    log:
        "logs/ani/blastn/{genome1}_vs_{genome2}.log",
    threads: 2
    shell:
        "blastn -task blastn -query {input.query} -db {params.db}"
        " -xdrop_gap 150 -evalue {params.evalue} -perc_identity {params.cut_id}"
        " -dust no -outfmt 6 -max_target_seqs 1 -max_hsps 1"
        " -out {output} -num_threads {threads} > {log} 2>&1"


rule ani_calculate:
    input:
        "intermediate/ani/blastn/{genome1}_vs_{genome2}.tsv",
    output:
        "intermediate/ani/pairs/{genome1}_vs_{genome2}.tsv",
    params:
        len_cut=100,
    run:
        write_value(output[0], wildcards.genome1, wildcards.genome2, cal_ani(input[0], params.len_cut))


rule ani_aggregate:
    input:
        expand("intermediate/ani/pairs/{genome1}_vs_{genome2}.tsv", zip, genome1=PAIR_G1, genome2=PAIR_G2),
    output:
        "ANI_results.tsv",
    run:
        with open(output[0], "w") as out:
            out.write("genome1\tgenome2\tANI\n")
            for path in input:
                with open(path) as fh:
                    out.write(fh.read())


rule ani_heatmap:
    input:
        "ANI_results.tsv",
    output:
        "ANI_heatmap.pdf",
    log:
        "logs/ani/heatmap.log",
    script:
        "../scripts/heatmap.py"
