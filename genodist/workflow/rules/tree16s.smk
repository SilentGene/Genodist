# SPDX-License-Identifier: AGPL-3.0-or-later
# 16S rRNA: barrnap -> longest copy per genome -> MAFFT -> trimAl -> IQ-TREE / FastTree,
# plus pairwise identities from the alignment (reported through rules/report.smk as "16S").
from genodist.core.rrna import alignment_identities, longest_16s
from genodist.core.tables import fmt, write_matrix
from genodist.core.tree import output_files

RRNA_KINGDOM = config.get("rrna_kingdom", "bac")
RRNA_MIN_LENGTH = int(config.get("rrna_min_length", 1000))
TREE_PROGRAM = config.get("tree_program", "iqtree")
if TREE_PROGRAM not in ("iqtree", "fasttree"):
    raise ValueError(f"config['tree_program'] must be 'iqtree' or 'fasttree', got {TREE_PROGRAM!r}")
MIN_GENOMES = 3

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = output_files("16S") + [
    "16S_summary.tsv",
    "16S_sequences.fna",
    "16S_alignment.fasta",
    f"16S_{TREE_PROGRAM}.nwk",
]


rule rrna_barrnap:
    input:
        input_fasta,
    output:
        "intermediate/16s/barrnap/{genome}.gff",
    params:
        kingdom=RRNA_KINGDOM,
    log:
        "logs/16s/barrnap/{genome}.log",
    shell:
        "barrnap --kingdom {params.kingdom} --threads 1 --quiet {input} > {output} 2> {log}"


rule rrna_longest:
    input:
        gff="intermediate/16s/barrnap/{genome}.gff",
        genome=input_fasta,
    output:
        fasta="intermediate/16s/longest/{genome}.fna",
        info="intermediate/16s/longest/{genome}.tsv",
    run:
        hit, seq, copies = longest_16s(input.gff, input.genome)
        with open(output.fasta, "w") as fh:
            if hit is not None:
                fh.write(f">{wildcards.genome}\n{seq}\n")
        with open(output.info, "w") as fh:
            if hit is None:
                fh.write(f"{wildcards.genome}\t0\t0\tNA\tNA\n")
            else:
                loc = f"{hit.contig}:{hit.start}-{hit.end}({hit.strand})"
                fh.write(f"{wildcards.genome}\t{copies}\t{hit.length}\t{'yes' if hit.partial else 'no'}\t{loc}\n")


rule rrna_collect:
    input:
        fasta=expand("intermediate/16s/longest/{genome}.fna", genome=NAMES),
        info=expand("intermediate/16s/longest/{genome}.tsv", genome=NAMES),
    output:
        fasta="16S_sequences.fna",
        summary="16S_summary.tsv",
    params:
        min_length=RRNA_MIN_LENGTH,
    log:
        "logs/16s/collect.log",
    run:
        used, excluded = [], []
        with open(output.summary, "w") as summ, open(output.fasta, "w") as out:
            summ.write("genome\t16S_copies\tlongest_length\tpartial\tlocation\tstatus\n")
            for info_path, fasta_path in zip(input.info, input.fasta):
                name, copies, length, partial, loc = open(info_path).read().rstrip("\n").split("\t")
                if int(copies) == 0:
                    status = "excluded: no 16S rRNA found"
                elif int(length) < params.min_length:
                    status = f"excluded: longest 16S shorter than {params.min_length} bp"
                else:
                    status = "used"
                    out.write(open(fasta_path).read())
                (used if status == "used" else excluded).append(name)
                summ.write(f"{name}\t{copies}\t{length}\t{partial}\t{loc}\t{status}\n")
        with open(log[0], "w") as fh:
            print(f"{len(used)} genomes used, {len(excluded)} excluded: {', '.join(excluded) or '-'}", file=fh)
        if len(used) < MIN_GENOMES:
            raise ValueError(
                f"Only {len(used)} genome(s) with a usable 16S rRNA gene (need >= {MIN_GENOMES}); see {output.summary}"
            )


rule rrna_align:
    input:
        "16S_sequences.fna",
    output:
        "16S_alignment.fasta",
    log:
        "logs/16s/mafft.log",
    threads: max(1, min(8, workflow.cores))
    shell:
        # --threadit 0: no multithreading in iterative refinement, which would make results irreproducible
        "mafft --auto --thread {threads} --threadit 0 {input} > {output} 2> {log}"


rule rrna_trim:
    input:
        "16S_alignment.fasta",
    output:
        "intermediate/16s/alignment.trimmed.fasta",
    log:
        "logs/16s/trimal.log",
    shell:
        "trimal -in {input} -out {output} -automated1 > {log} 2>&1"


if TREE_PROGRAM == "iqtree":

    rule rrna_tree:
        input:
            "intermediate/16s/alignment.trimmed.fasta",
        output:
            "16S_iqtree.nwk",
        params:
            prefix="intermediate/16s/iqtree/16S",
        log:
            "logs/16s/iqtree.log",
        threads: max(1, min(8, workflow.cores))
        shell:
            # UFBoot needs >= 4 sequences
            "mkdir -p $(dirname {params.prefix}) && "
            'n=$(grep -c ">" {input}); boot=""; [ "$n" -ge 4 ] && boot="-B 1000"; '
            "iqtree -s {input} -m MFP $boot -T {threads} --seed 12345 --prefix {params.prefix} -redo > {log} 2>&1 && "
            "cp {params.prefix}.treefile {output}"

else:

    rule rrna_tree:
        input:
            "intermediate/16s/alignment.trimmed.fasta",
        output:
            "16S_fasttree.nwk",
        log:
            "logs/16s/fasttree.log",
        shell:
            "FastTree -nt -gtr -gamma {input} > {output} 2> {log}"


rule rrna_identity:
    input:
        "16S_alignment.fasta",
    output:
        table="16S_results.tsv",
        matrix="16S_matrix.tsv",
    run:
        pairs = alignment_identities(input[0])
        names = sorted({n for p in pairs for n in p[:2]})
        values = {}
        with open(output.table, "w") as fh:
            fh.write("genome1\tgenome2\tidentity\tcompared_columns\n")
            for a, b, ident, cols in pairs:
                values[(a, b)] = values[(b, a)] = ident
            for a in names:
                for b in names:
                    if a != b:
                        p = next(x for x in pairs if {x[0], x[1]} == {a, b})
                        fh.write(f"{a}\t{b}\t{fmt(p[2], 4)}\t{p[3]}\n")
        write_matrix(values, names, output.matrix)
