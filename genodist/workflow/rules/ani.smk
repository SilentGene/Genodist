# SPDX-License-Identifier: AGPL-3.0-or-later
# ANI: standard ANIb (blastn of 1020 nt fragments, Goris et al. 2007) or skani.
from genodist.core.ani import (
    ANIB_BLASTN_ARGS,
    ANIB_BLASTN_OUTFMT,
    ANIB_FRAGMENT_LENGTH,
    AniResult,
    parse_anib_blast,
    parse_skani_edges,
    read_ani_pair,
    write_ani_pair,
    write_ani_tables,
)
from genodist.core.fasta import fasta_length, fragment_genome

ANI_METHOD = config.get("ani_method", "anib")
if ANI_METHOD not in ("anib", "skani"):
    raise ValueError(f"config['ani_method'] must be 'anib' or 'skani', got {ANI_METHOD!r}")

BLASTN_DB_EXT = (".ndb", ".nhr", ".nin", ".not", ".nsq", ".ntf", ".nto")

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = ["ANI_results.tsv", "ANI_matrix.tsv", "ANI_heatmap.pdf"]


if ANI_METHOD == "anib":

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
            "makeblastdb -dbtype nucl -in {input} -out {params.db} -title {wildcards.genome} > {log} 2>&1"

    rule ani_fragment:
        input:
            input_fasta,
        output:
            "intermediate/ani/fragments/{genome}.fna",
        params:
            length=ANIB_FRAGMENT_LENGTH,
        log:
            "logs/ani/fragment/{genome}.log",
        run:
            n = fragment_genome(input[0], output[0], params.length)
            with open(log[0], "w") as fh:
                print(f"{n} fragments of <= {params.length} nt", file=fh)

    rule ani_blastn:
        input:
            query="intermediate/ani/fragments/{genome1}.fna",
            db=multiext("intermediate/ani/blastdb/{genome2}", *BLASTN_DB_EXT),
        output:
            temp("intermediate/ani/blastn/{genome1}_vs_{genome2}.tsv"),
        params:
            db="intermediate/ani/blastdb/{genome2}",
            args=ANIB_BLASTN_ARGS,
            outfmt=ANIB_BLASTN_OUTFMT,
        log:
            "logs/ani/blastn/{genome1}_vs_{genome2}.log",
        threads: 2
        shell:
            "blastn -query {input.query} -db {params.db} {params.args} -outfmt '{params.outfmt}'"
            " -num_threads {threads} -out {output} > {log} 2>&1"

    rule ani_anib_pair:
        input:
            blast="intermediate/ani/blastn/{genome1}_vs_{genome2}.tsv",
            query=lambda wc: GENOMES[wc.genome1],
        output:
            "intermediate/ani/pairs/{genome1}_vs_{genome2}.tsv",
        run:
            ani, af, _ = parse_anib_blast(input.blast, fasta_length(input.query))
            write_ani_pair(output[0], AniResult(wildcards.genome1, wildcards.genome2, ani, af))

    def ani_results(input):
        return [read_ani_pair(p) for p in input]

    rule ani_aggregate:
        input:
            expand("intermediate/ani/pairs/{genome1}_vs_{genome2}.tsv", zip, genome1=PAIR_G1, genome2=PAIR_G2),
        output:
            table="ANI_results.tsv",
            matrix="ANI_matrix.tsv",
        run:
            write_ani_tables(ani_results(input), NAMES, output.table, output.matrix)

else:  # skani

    rule ani_skani:
        input:
            [GENOMES[n] for n in NAMES],
        output:
            edges="intermediate/ani/skani/skani_edges.tsv",
            filelist="intermediate/ani/skani/genomes.txt",
        log:
            "logs/ani/skani.log",
        threads: workflow.cores
        shell:
            "printf '%s\\n' {input} > {output.filelist} && "
            "skani triangle -l {output.filelist} -E -t {threads} -o {output.edges} > {log} 2>&1"

    rule ani_aggregate:
        input:
            "intermediate/ani/skani/skani_edges.tsv",
        output:
            table="ANI_results.tsv",
            matrix="ANI_matrix.tsv",
        run:
            file_to_name = {path: name for name, path in GENOMES.items()}
            write_ani_tables(parse_skani_edges(input[0], file_to_name), NAMES, output.table, output.matrix)


rule ani_heatmap:
    input:
        "ANI_results.tsv",
    output:
        "ANI_heatmap.pdf",
    log:
        "logs/ani/heatmap.log",
    script:
        "../scripts/heatmap.py"
