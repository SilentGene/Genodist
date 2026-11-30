# SPDX-License-Identifier: AGPL-3.0-or-later
# Pan-genome. Proteins / Prodigal genes come from proteins.smk.
#   --method orthofinder (default): OrthoFinder 3 orthogroups; works from closely related strains to
#       different families. Trees: concatenated single-copy orthologues (CoreGenome), OrthoFinder's
#       STAG/STRIDE species tree, and gene-family presence/absence (GeneContent).
#   --method panaroo: Panaroo, for genomes of one species (annotation-error aware). Trees: core-gene
#       nucleotide alignment (CoreGenome) and presence/absence (GeneContent).
# CoreGenome and GeneContent pairwise values are reported through rules/report.smk.
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from genodist.core.fasta import read_fasta
from genodist.core.markers import protein_identity
from genodist.core.pangenome import (
    core_alignment_identities,
    gene_content_similarity,
    orthofinder_families,
    read_rtab,
    write_rtab,
)
from genodist.core.tables import fmt, write_matrix
from genodist.core.tree import output_files

PAN_METHOD = config.get("pangenome_method", "orthofinder")
if PAN_METHOD not in ("orthofinder", "panaroo"):
    raise ValueError(f"config['pangenome_method'] must be 'orthofinder' or 'panaroo', got {PAN_METHOD!r}")
if PAN_METHOD == "panaroo" and INPUT_TYPE != "dna":
    raise ValueError("Panaroo needs genome sequences (-g), not proteins")
if len(NAMES) < 3:
    raise ValueError("The pan-genome workflow needs at least 3 genomes")

PANAROO_MODE = config.get("panaroo_clean_mode", "strict")
CORE_THRESHOLD = float(config.get("core_threshold", 0.95))
TREE_PROGRAM = config.get("tree_program", "iqtree")
FEW_CORE_GENES = 50  # warn below this many core genes / single-copy orthogroups
ALPHABET = "AA" if PAN_METHOD == "orthofinder" else "DNA"
PANDIR = f"intermediate/pangenome/{PAN_METHOD}"

# Final outputs; requested by `rule all` in the main Snakefile
FINAL_OUTPUTS = (
    output_files("CoreGenome")
    + output_files("GeneContent")
    + [
        "Pangenome_summary.txt",
        "Pangenome_presence_absence.Rtab",
        "CoreGenome_alignment.aln",
        f"CoreGenome_{TREE_PROGRAM}.nwk",
    ]
    + (["SpeciesTree_STAG.nwk"] if PAN_METHOD == "orthofinder" else [])
)


def _warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)


if PAN_METHOD == "orthofinder":
    OFRES = f"{PANDIR}/out/Results_genodist"

    rule pangenome_of_input:
        """Proteins named <genome>__<id> so every gene ID is unique across genomes."""
        input:
            "intermediate/proteins/{genome}.faa",
        output:
            f"{PANDIR}/input/{{genome}}.faa",
        run:
            with open(output[0], "w") as out:
                for header, seq in read_fasta(input[0]):
                    out.write(f">{wildcards.genome}__{header.split()[0]}\n{seq}\n")

    rule pangenome_orthofinder:
        input:
            expand(f"{PANDIR}/input/{{genome}}.faa", genome=NAMES),
        output:
            orthogroups=f"{OFRES}/Orthogroups/Orthogroups.tsv",
            unassigned=f"{OFRES}/Orthogroups/Orthogroups_UnassignedGenes.tsv",
            single_copy=f"{OFRES}/Orthogroups/Orthogroups_SingleCopyOrthologs.txt",
            species_tree=f"{OFRES}/Species_Tree/SpeciesTree_rooted.txt",
            stats=f"{OFRES}/Comparative_Genomics_Statistics/Statistics_Overall.tsv",
        params:
            indir=f"{PANDIR}/input",
            outdir=f"{PANDIR}/out",
        log:
            "logs/pangenome/orthofinder.log",
        threads: max(1, workflow.cores)
        shell:
            # OrthoFinder refuses to reuse a results directory: start from a clean one
            "rm -rf {params.outdir} && "
            "orthofinder -f {params.indir} -o {params.outdir} -n genodist -t {threads} -a {threads} > {log} 2>&1"

    rule pangenome_of_publish:
        input:
            orthogroups=f"{OFRES}/Orthogroups/Orthogroups.tsv",
            unassigned=f"{OFRES}/Orthogroups/Orthogroups_UnassignedGenes.tsv",
            single_copy=f"{OFRES}/Orthogroups/Orthogroups_SingleCopyOrthologs.txt",
            species_tree=f"{OFRES}/Species_Tree/SpeciesTree_rooted.txt",
            stats=f"{OFRES}/Comparative_Genomics_Statistics/Statistics_Overall.tsv",
        output:
            rtab="Pangenome_presence_absence.Rtab",
            summary="Pangenome_summary.txt",
            species_tree="SpeciesTree_STAG.nwk",
        run:
            families = orthofinder_families(input.orthogroups, input.unassigned)
            write_rtab(families, NAMES, output.rtab)
            n_core = sum(all(g in members for g in NAMES) for members in families.values())
            n_sco = sum(1 for line in open(input.single_copy) if line.strip())
            with open(output.summary, "w") as fh:
                fh.write(f"Genomes\t{len(NAMES)}\n")
                fh.write(f"Gene families (orthogroups + unassigned genes)\t{len(families)}\n")
                fh.write(f"Core families (present in all genomes)\t{n_core}\n")
                fh.write(f"Single-copy core orthogroups (used for the CoreGenome tree)\t{n_sco}\n")
                fh.write("\n# OrthoFinder Statistics_Overall.tsv\n")
                fh.write(open(input.stats).read())
            with open(output.species_tree, "w") as fh:
                fh.write(open(input.species_tree).read().strip() + "\n")
            if n_sco < FEW_CORE_GENES:
                _warn(f"only {n_sco} single-copy core orthogroups; the CoreGenome tree may be poorly resolved")

    rule pangenome_core_alignment:
        """MAFFT per single-copy orthogroup -> concatenation -> trimAl (-automated1)."""
        input:
            single_copy=f"{OFRES}/Orthogroups/Orthogroups_SingleCopyOrthologs.txt",
        output:
            "CoreGenome_alignment.aln",
        params:
            seqdir=f"{OFRES}/Single_Copy_Ortholog_Sequences",
            workdir=f"{PANDIR}/core_alignment",
        log:
            "logs/pangenome/core_alignment.log",
        threads: max(1, min(8, workflow.cores))
        run:
            ogs = [line.strip() for line in open(input.single_copy) if line.strip()]
            if not ogs:
                raise ValueError("OrthoFinder found no single-copy orthogroup present in all genomes")
            work = Path(params.workdir)
            work.mkdir(parents=True, exist_ok=True)
            def align(og):
                """One single-threaded MAFFT per orthogroup; orthogroups run in parallel."""
                aln = work / f"{og}.afa"
                with open(aln, "w") as fh:
                    proc = subprocess.run(
                        ["mafft", "--auto", "--thread", "1", "--quiet", f"{params.seqdir}/{og}.fa"],
                        stdout=fh, stderr=subprocess.PIPE, text=True,
                    )  # fmt: skip
                if proc.returncode:
                    raise RuntimeError(f"mafft failed on {og}: {proc.stderr}")
                return aln

            parts = {g: [] for g in NAMES}
            with open(log[0], "w") as err, ThreadPoolExecutor(max_workers=threads) as pool:
                for aln in pool.map(align, ogs):  # map() keeps the orthogroup order
                    for header, seq in read_fasta(aln):
                        parts[header.split("__")[0]].append(seq)
                concat = work / "concatenated.afa"
                with open(concat, "w") as fh:
                    for g in NAMES:
                        fh.write(f">{g}\n{''.join(parts[g])}\n")
                subprocess.run(["trimal", "-in", str(concat), "-out", output[0], "-automated1"],
                               stdout=err, stderr=err, check=True)  # fmt: skip
                print(f"{len(ogs)} single-copy orthogroups concatenated and trimmed", file=err)

else:  # panaroo

    rule pangenome_gff:
        """Prokka-style GFF3 (features + ##FASTA) for Panaroo, named after the genome."""
        input:
            gff="intermediate/prodigal/{genome}.gff",
            fasta=input_fasta,
        output:
            f"{PANDIR}/gff/{{genome}}.gff",
        run:
            with open(output[0], "w") as out:
                out.write("##gff-version 3\n")
                with open(input.gff) as fh:
                    out.writelines(line for line in fh if line.strip() and not line.startswith("#"))
                out.write("##FASTA\n")
                for header, seq in read_fasta(input.fasta):
                    out.write(f">{header.split()[0]}\n{seq}\n")

    rule pangenome_panaroo:
        input:
            expand(f"{PANDIR}/gff/{{genome}}.gff", genome=NAMES),
        output:
            summary=f"{PANDIR}/out/summary_statistics.txt",
            rtab=f"{PANDIR}/out/gene_presence_absence.Rtab",
            core=f"{PANDIR}/out/core_gene_alignment_filtered.aln",
        params:
            outdir=f"{PANDIR}/out",
            mode=PANAROO_MODE,
            core=CORE_THRESHOLD,
        log:
            "logs/pangenome/panaroo.log",
        threads: max(1, min(8, workflow.cores))
        run:
            cmd = ["panaroo", "-i", *input, "-o", params.outdir, "--clean-mode", params.mode, "-a", "core",
                   "--aligner", "mafft", "--core_threshold", str(params.core), "-t", str(threads)]  # fmt: skip
            with open(log[0], "w") as fh:
                subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=True)
            if not Path(output.core).exists():
                raise ValueError(
                    "Panaroo found no core genes: these genomes are too divergent for Panaroo, which is meant for "
                    "genomes of one species. Use `--method orthofinder` (default) instead."
                )

    rule pangenome_panaroo_publish:
        input:
            summary=f"{PANDIR}/out/summary_statistics.txt",
            rtab=f"{PANDIR}/out/gene_presence_absence.Rtab",
            core=f"{PANDIR}/out/core_gene_alignment_filtered.aln",
        output:
            summary="Pangenome_summary.txt",
            rtab="Pangenome_presence_absence.Rtab",
            core="CoreGenome_alignment.aln",
        run:
            for src, dst in ((input.summary, output.summary), (input.rtab, output.rtab), (input.core, output.core)):
                Path(dst).write_text(Path(src).read_text())
            n_core = int(next(line.split("\t")[-1] for line in open(input.summary) if line.startswith("Core genes")))
            if n_core < FEW_CORE_GENES:
                _warn(
                    f"Panaroo found only {n_core} core genes: these genomes are probably too divergent for Panaroo "
                    "(meant for one species); consider `--method orthofinder`"
                )


if TREE_PROGRAM == "iqtree":

    rule pangenome_tree:
        input:
            "CoreGenome_alignment.aln",
        output:
            "CoreGenome_iqtree.nwk",
        params:
            prefix=f"{PANDIR}/iqtree/CoreGenome",
            alphabet=ALPHABET,
            models="-mset LG,WAG,JTT" if ALPHABET == "AA" else "",
        log:
            "logs/pangenome/iqtree.log",
        threads: max(1, min(8, workflow.cores))
        shell:
            "mkdir -p $(dirname {params.prefix}) && "
            'n=$(grep -c ">" {input}); boot=""; [ "$n" -ge 4 ] && boot="-B 1000"; '
            "iqtree -s {input} -st {params.alphabet} -m MFP {params.models} $boot -T {threads} --seed 12345 "
            "--prefix {params.prefix} -redo > {log} 2>&1 && cp {params.prefix}.treefile {output}"

else:

    rule pangenome_tree:
        input:
            "CoreGenome_alignment.aln",
        output:
            "CoreGenome_fasttree.nwk",
        params:
            model="-lg -gamma" if ALPHABET == "AA" else "-nt -gtr -gamma",
        log:
            "logs/pangenome/fasttree.log",
        shell:
            "FastTree {params.model} {input} > {output} 2> {log}"


rule pangenome_gene_content:
    input:
        "Pangenome_presence_absence.Rtab",
    output:
        table="GeneContent_results.tsv",
        matrix="GeneContent_matrix.tsv",
    run:
        _, present = read_rtab(input[0])
        names = sorted(present)
        values, by_pair = {}, {}
        for a, b, jac, shared, n1, n2 in gene_content_similarity(present):
            by_pair[(a, b)] = (jac, shared, n1, n2)
            by_pair[(b, a)] = (jac, shared, n2, n1)
            values[(a, b)] = values[(b, a)] = jac
        with open(output.table, "w") as fh:
            fh.write("genome1\tgenome2\tjaccard\tshared_families\tfamilies1\tfamilies2\n")
            for a in names:
                for b in names:
                    if a != b:
                        jac, shared, n1, n2 = by_pair[(a, b)]
                        fh.write(f"{a}\t{b}\t{fmt(jac, 4)}\t{shared}\t{n1}\t{n2}\n")
        write_matrix(values, names, output.matrix)


rule pangenome_core_identity:
    input:
        "CoreGenome_alignment.aln",
    output:
        table="CoreGenome_results.tsv",
        matrix="CoreGenome_matrix.tsv",
    run:
        if ALPHABET == "DNA":
            pairs = core_alignment_identities(input[0])
        else:
            seqs = [(h.split()[0], s) for h, s in read_fasta(input[0])]
            pairs = [
                (a, b, *protein_identity(sa, sb)) for i, (a, sa) in enumerate(seqs) for b, sb in seqs[i + 1 :]
            ]
        names = sorted({p[0] for p in pairs} | {p[1] for p in pairs})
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
