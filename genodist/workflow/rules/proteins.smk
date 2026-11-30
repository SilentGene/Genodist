# SPDX-License-Identifier: AGPL-3.0-or-later
# Protein preparation and all-vs-all (per ordered genome pair) protein searches,
# shared by the AAI and POCP modules. Running `genodist aai` and `genodist pocp` into the
# same output directory with the same search settings reuses the searches.
from genodist.core.aai import SEARCH_OUTFMT_FIELDS
from genodist.core.fasta import count_sequences, prepare_proteins

SEARCH_PROGRAM = config.get("search_program", "blast")
if SEARCH_PROGRAM not in ("blast", "diamond"):
    raise ValueError(f"config['search_program'] must be 'blast' or 'diamond', got {SEARCH_PROGRAM!r}")
SEARCH_EVALUE = float(config.get("search_evalue", 1e-5))
DIAMOND_SENSITIVITY = config.get("diamond_sensitivity", "very-sensitive")
# Up to this many targets per query are kept, so that the best hit (by bitscore) is found reliably
SEARCH_MAX_TARGETS = 10

BLASTP_DB_EXT = (".pdb", ".phr", ".pin", ".pot", ".psq", ".ptf", ".pto")
SEARCH_DIR = f"intermediate/search/{SEARCH_PROGRAM}"
SEARCH_HITS = f"{SEARCH_DIR}/hits/{{genome1}}_vs_{{genome2}}.tsv"


if INPUT_TYPE == "dna":

    rule prodigal:
        input:
            input_fasta,
        output:
            faa="intermediate/prodigal/{genome}.faa",
            ffn="intermediate/prodigal/{genome}.ffn",
            gff="intermediate/prodigal/{genome}.gff",
        log:
            "logs/prodigal/{genome}.log",
        shell:
            "prodigal -i {input} -a {output.faa} -d {output.ffn} -o {output.gff} -f gff -q > {log} 2>&1"


def protein_fasta(wildcards):
    if INPUT_TYPE == "protein":
        return GENOMES[wildcards.genome]
    return f"intermediate/prodigal/{wildcards.genome}.faa"


rule prepare_proteins:
    input:
        protein_fasta,
    output:
        "intermediate/proteins/{genome}.faa",
    log:
        "logs/prepare_proteins/{genome}.log",
    run:
        n = prepare_proteins(input[0], output[0])
        with open(log[0], "w") as fh:
            print(f"{n} proteins", file=fh)
        if n == 0:
            raise ValueError(f"No protein sequences in {input[0]}")


def protein_count(path):
    return count_sequences(path)


if SEARCH_PROGRAM == "blast":

    rule makeblastdb_prot:
        input:
            "intermediate/proteins/{genome}.faa",
        output:
            multiext(f"{SEARCH_DIR}/db/{{genome}}", *BLASTP_DB_EXT),
        params:
            db=f"{SEARCH_DIR}/db/{{genome}}",
        log:
            "logs/search/makeblastdb/{genome}.log",
        shell:
            "makeblastdb -dbtype prot -in {input} -out {params.db} > {log} 2>&1"

    rule protein_search:
        input:
            query="intermediate/proteins/{genome1}.faa",
            db=multiext(f"{SEARCH_DIR}/db/{{genome2}}", *BLASTP_DB_EXT),
        output:
            SEARCH_HITS,
        params:
            db=f"{SEARCH_DIR}/db/{{genome2}}",
            evalue=SEARCH_EVALUE,
            max_targets=SEARCH_MAX_TARGETS,
            outfmt=SEARCH_OUTFMT_FIELDS,
        log:
            "logs/search/blastp/{genome1}_vs_{genome2}.log",
        threads: 2
        shell:
            "blastp -query {input.query} -db {params.db} -evalue {params.evalue}"
            " -max_target_seqs {params.max_targets} -outfmt '6 {params.outfmt}'"
            " -num_threads {threads} -out {output} > {log} 2>&1"

else:  # diamond

    rule diamond_makedb:
        input:
            "intermediate/proteins/{genome}.faa",
        output:
            f"{SEARCH_DIR}/db/{{genome}}.dmnd",
        log:
            "logs/search/diamond_makedb/{genome}.log",
        shell:
            "diamond makedb --in {input} --db {output} --threads 1 > {log} 2>&1"

    rule protein_search:
        input:
            query="intermediate/proteins/{genome1}.faa",
            db=f"{SEARCH_DIR}/db/{{genome2}}.dmnd",
        output:
            SEARCH_HITS,
        params:
            evalue=SEARCH_EVALUE,
            max_targets=SEARCH_MAX_TARGETS,
            outfmt=SEARCH_OUTFMT_FIELDS,
            sensitivity="" if DIAMOND_SENSITIVITY == "default" else f"--{DIAMOND_SENSITIVITY}",
        log:
            "logs/search/diamond/{genome1}_vs_{genome2}.log",
        threads: 2
        shell:
            "diamond blastp --query {input.query} --db {input.db} {params.sensitivity}"
            " --evalue {params.evalue} --max-target-seqs {params.max_targets}"
            " --outfmt 6 {params.outfmt} --threads {threads} --out {output} > {log} 2>&1"


def pair_inputs(wildcards):
    """Search results in both directions plus both proteomes for an unordered pair."""
    g1, g2 = wildcards.genome1, wildcards.genome2
    return {
        "hits12": SEARCH_HITS.format(genome1=g1, genome2=g2),
        "hits21": SEARCH_HITS.format(genome1=g2, genome2=g1),
        "prot1": f"intermediate/proteins/{g1}.faa",
        "prot2": f"intermediate/proteins/{g2}.faa",
    }
