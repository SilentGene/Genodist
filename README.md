# 🧬 GenoDist

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

> 🔬 A Snakemake-based bioinformatics tool for efficiently calculating genomic distances among multiple genomes using diverse metrics, including ANI, AAI, 16S rRNA genes, housekeeping genes, and pan-genome information.

## 📝 STILL IN PROGRESS
- [x] ANI
- [x] AAI
- [x] POCP
- [x] 16S rRNA
- [x] Housekeeping genes - GTDB bac120 / ar53
- [x] Housekeeping genes - UBCG (92 genes)
- [x] Housekeeping genes - 27 conserved COGs across the tree of life (Moody et al. 2022)
- [x] Pan-genome (OrthoFinder 3 / Panaroo): core-genome tree, species tree and gene-content similarity

## 📊 Overview

GenoDist is a versatile bioinformatics software designed to analyze genomic relationships by calculating distances between multiple genomes through various established methods, including ANI, AAI, 16S rRNA phylogeny, housekeeping gene trees, and pan-genome trees. Built with Snakemake, GenoDist offers efficient parallel execution, comprehensive logging, and robust checkpointing, allowing analyses to resume seamlessly from interruption points. This makes GenoDist ideal for high-throughput genomic studies, providing both computational efficiency and ease-of-use.

## 🚀 Features

- **Multiple metrics** 🧮 - Supports ANI, AAI, 16S tree, house-keeping gene tree, pan-genome tree
- **Format Flexibility** 📁 - Works with genomic contigs (DNA) and proteomes (proteins)
- **Visualization Tools** 📈 - Built-in plotting capabilities for distance matrices
- **Parallel Processing** 🔄 - Utilizes available cores for maximum performance
- **Continue from Stopped** 🛑 - Automatically resumes calculations if interrupted

## 🌐 Web version

ANI, AAI and POCP can also be computed **in your browser**, with no installation and no upload of your
sequences: see [`web_tool/`](web_tool/) (deployed with GitHub Pages). It runs the same code as the
command-line tool (BLAST+/DIAMOND compiled to WebAssembly, GenoDist's Python code in Pyodide) and gives
identical results; it is meant for small sets of genomes.

## 🛠️ Installation

GenoDist relies on external tools (BLAST+, DIAMOND, Prodigal, skani, barrnap, HMMER, MAFFT, trimAl, IQ-TREE, FastTree, OrthoFinder, Panaroo) from bioconda, so install it into a
conda or pixi environment rather than with plain `pip`.

### With pixi
```bash
git clone https://github.com/SilentGene/Genodist.git
cd Genodist
pixi install
pixi run genodist --help
```

### With conda / mamba
```bash
git clone https://github.com/SilentGene/Genodist.git
cd Genodist
conda env create -f environment.yaml
conda activate genodist
genodist --help
```

## 📖 Usage

```bash
# ANI from genome sequences
genodist ani -g genome_folder -o output_folder              # standard ANIb (default)
genodist ani -g genome_folder -o output_folder -m skani     # fast, for many genomes

# AAI from genome sequences (genes predicted with Prodigal) or from protein sequences
genodist aai -g genome_folder -o output_folder
genodist aai -p protein_folder -o output_folder
genodist aai -p protein_folder -o output_folder --program diamond   # much faster

# POCP (percentage of conserved proteins), from genomes or proteins
genodist pocp -p protein_folder -o output_folder

# Marker-gene (housekeeping) trees: build the HMM database once (~390 MB download, ~30 MB kept)
genodist download markers -o markerdb                  # or: --from-gtdbtk $GTDBTK_DATA_PATH
genodist markers --db markerdb -s bac120 -g genome_folder -o output_folder
#   -s bac120 | ar53 (GTDB), ubcg (92 UBCG genes), cog27 | cog25 (Moody et al. 2022); or export GENODIST_MARKER_DB=markerdb

# Pan-genome: core-genome tree, species tree and gene-content (presence/absence) similarity
genodist pangenome -g genome_folder -o output_folder                # OrthoFinder 3 (default; -p also works)
genodist pangenome -g genome_folder -o output_folder -m panaroo     # strains of one species

# 16S rRNA tree and pairwise identities
genodist 16s -g genome_folder -o output_folder                    # IQ-TREE (default)
genodist 16s -g genome_folder -o output_folder --tree fasttree    # faster

# Common options
#   -x/--ext       input file extension (default: auto-detected, e.g. fna/fa/fasta or faa)
#   -t/--threads   CPU cores (default: all cores available to the job, honouring PBS/Slurm allocations)
#   -n/--dry-run   show the jobs that would run
#   -v/--verbose   print the shell command of each job
genodist ani --help

# Extra Snakemake options go after "--"
genodist ani -g genome_folder -o output_folder -- --forceall
```

Each input file is one genome; its name without the extension is used as the genome name.

### Outputs

Every analysis writes the same set of files, named after the measure (`ANI`, `AAI` or `POCP`):

| File | Content |
|---|---|
| `<M>_results.tsv` | every genome pair, with measure-specific details (see below) |
| `<M>_matrix.tsv` | square similarity matrix (rows = genome1/query, columns = genome2/reference); `NA` = not estimated |
| `<M>_distance.tsv` | 100 − similarity, symmetrised (mean of both directions for ANIb); missing pairs get the largest observed distance |
| `<M>_UPGMA.nwk`, `<M>_NJ.nwk` | UPGMA and neighbour-joining trees from the distance matrix (Newick) |
| `<M>_heatmap.pdf`, `.png` | heatmap ordered by UPGMA clustering; values are written in the cells for up to 30 genomes |

### ANI methods

| `--method` | Description |
|---|---|
| `anib` (default) | ANIb as defined by Goris et al. (2007) and implemented in JSpecies/pyani: the query genome is cut into consecutive 1020 nt fragments, searched with blastn against the reference; fragments aligning over >70% of their length with >30% identity (recalculated over the whole fragment) are kept, and ANI is the mean identity of their best hits. Directional: both A→B and B→A are reported. |
| `skani` | [skani](https://github.com/bluenote-1577/skani) (Shaw & Yu 2023). Much faster and suited to hundreds of genomes; ANI is symmetric. Pairs below ~80% ANI are not estimated and are reported as `NA`. |

Outputs: `ANI_results.tsv` (genome1, genome2, ANI, AF = % of genome1 aligned), `ANI_matrix.tsv`
(rows = query, columns = reference) and `ANI_heatmap.pdf`.

### AAI

AAI is computed from reciprocal best hits (RBH), following [CompareM](https://github.com/dparks1134/CompareM):
for each protein, the hit with the highest bitscore that passes `--min-identity` (default 30%),
`--min-coverage` (default 70% of the query protein) and `--evalue` (default 1e-5) is its best hit;
two proteins are orthologs if each is the other's best hit. AAI is the mean identity of all
orthologs (averaged over both search directions). Searches use BLASTP (`--program blast`, default)
or DIAMOND (`--program diamond`, see `--sensitivity`).

Outputs: `AAI_results.tsv` (genome1, genome2, AAI, SD, orthologs, proteins1, proteins2,
OF = orthologs / min(proteins1, proteins2) × 100), `AAI_matrix.tsv` and `AAI_heatmap.pdf`.

### POCP

POCP follows Qin et al. (2014, *J Bacteriol* 196:2210): a protein is *conserved* if it has a BLASTP hit
in the other genome with e-value < 1e-5, identity > 40% and an alignable region > 50% of its length;
POCP = (C1 + C2) / (T1 + T2) × 100, where C are conserved and T total proteins. Values around 50%
were proposed as a genus boundary. As in [POCP-nf](https://github.com/hoelzer/pocp), the alignable
region is the BLAST alignment length relative to the query length, so results are directly comparable
with POCP-nf. `--program diamond` is available for speed (results differ by
< 1 POCP point on the test genomes). Running `genodist aai` and `genodist pocp` into the same output
directory with the same search settings reuses the protein searches.

Outputs: `POCP_results.tsv` (genome1, genome2, POCP, conserved1, conserved2, proteins1, proteins2),
`POCP_matrix.tsv` and `POCP_heatmap.pdf`.

### 16S rRNA

16S rRNA genes are predicted with [barrnap](https://github.com/tseemann/barrnap) (`--kingdom bac|arc`)
and the **longest copy** of each genome is used; genomes without a 16S gene, or whose longest copy is
shorter than `--min-length` (default 1000 bp), are reported and excluded. Sequences are aligned with
MAFFT (`--auto`), trimmed with trimAl (`-automated1`) and a tree is built with IQ-TREE
(ModelFinder + 1000 ultrafast bootstraps, `--tree iqtree`, default) or FastTree (GTR+Γ, `--tree fasttree`).
Pairwise identities are computed from the untrimmed alignment over the overlapping region
(internal gaps count as differences) and are reported like the other measures as `16S_*` files.

Extra outputs: `16S_summary.tsv` (16S copies per genome, length, location, used/excluded),
`16S_sequences.fna`, `16S_alignment.fasta` and `16S_iqtree.nwk` / `16S_fasttree.nwk`.

### Marker-gene trees

| `--set` | Markers | Models | Search cutoff |
|---|---|---|---|
| `bac120`, `ar53` | GTDB bacterial (120) / archaeal (53) markers, as defined in GTDB-Tk | Pfam 33.1 + TIGRFAM 15.0 | TIGRFAM `--cut_nc`, Pfam `--cut_ga` (as GTDB-Tk) |
| `ubcg` | 92 UBCG genes (Na et al. 2018) | the TIGRFAM (or Pfam) model listed for each gene by EzBioCloud | as above |
| `cog27` | 27 top-ranked vertically evolving markers of Moody et al. (2022, *eLife* 11:e66695), Bacteria + Archaea | built with hmmbuild from the authors' curated sequences (figshare, CC BY 4.0) | `-E 1e-5` (as the paper) |
| `cog25` | the authors' 25-marker set: `cog27` without COG0480 (EF-G, paralogous copies in Bacteria) and COG5257 (eIF-2γ, absent from Bacteria, where it hits EF-Tu); **use this one for bacteria-only data** | same as `cog27` | same |

`genodist download markers -o DIR` builds the database: it streams Pfam 33.1 and TIGRFAM 15.0 and keeps only
the models needed, and reads just the 27 curated sequence files from the Moody et al. figshare archive
(HTTP range requests) to build the COG27 profiles. With an existing GTDB-Tk installation,
`--from-gtdbtk $GTDBTK_DATA_PATH` takes Pfam/TIGRFAM models from there instead.

Proteins are predicted with Prodigal (`-g`) or given directly (`-p`). Each protein is assigned to the marker
it scores best against. Markers found in several copies: for `bac120`/`ar53` the marker is used only if all
copies are identical and is otherwise treated as missing, as in GTDB-Tk; for the other sets the
best-scoring copy is used. Copy numbers are reported in `<S>_markers.tsv` (`*` = excluded multi-copy marker).
Markers are aligned to their HMM with `hmmalign` (match columns only) and concatenated, missing markers
as gaps; genomes with fewer than `--min-completeness` (default 50%) of the markers are excluded.
Trees are inferred with IQ-TREE (ModelFinder over LG/WAG/JTT + UFBoot) or FastTree (LG+Γ).

This reproduces the marker *sets*, not the full GTDB-Tk or UBCG pipelines. Marker identification, the
per-marker `hmmalign` alignment (match columns) and multi-copy handling follow GTDB-Tk, but the
concatenated alignment is **not masked** with GTDB's canonical mask (all columns are kept) and contains only
your genomes (no GTDB reference sequences, no taxonomy assignment); there is no UBCG gene-support index.

Outputs (`<S>` = `bac120`, `ar53`, `UBCG`, `COG27` or `COG25`): `<S>_summary.tsv` (completeness per genome),
`<S>_markers.tsv` (copies of every marker in every genome), `<S>_alignment.faa`, `<S>_iqtree.nwk` /
`<S>_fasttree.nwk`, and pairwise identities over shared alignment columns as `<S>_results.tsv`,
`<S>_matrix.tsv`, distance matrix, UPGMA/NJ trees and heatmap.
Re-running the same command resumes an interrupted analysis. Intermediate files are kept in
`output_folder/intermediate/` and logs in `output_folder/logs/`.


### Pan-genome

| `--method` | Use for | How gene families are built |
|---|---|---|
| `orthofinder` (default) | anything from strains of a species to different families | [OrthoFinder 3](https://github.com/OrthoFinder/OrthoFinder) orthogroups (DIAMOND all-vs-all, length/distance-normalised scores, MCL; no fixed identity cut-off) |
| `panaroo` | strains of **one species** | [Panaroo](https://github.com/gtonkinhill/panaroo) (`--clean-mode`, default `strict`); corrects fragmented / missing / contaminating gene calls, so gene presence/absence between strains is more reliable |

Panaroo clusters at high identity (CD-HIT 98%, families ≥ 70%), so genomes of different species share few or
no core genes: GenoDist warns below 50 core genes and stops with an explanation when there are none.
On the test data, five *Chlamydia* species gave 9 Panaroo core genes but 563 single-copy orthogroups with
OrthoFinder; within *C. trachomatis*, Panaroo's gene-content similarities were 1–2 points higher than
OrthoFinder's, reflecting its annotation-error correction.

Trees and pairwise measures (the same file names for both methods):

* **CoreGenome**: OrthoFinder — protein alignments (MAFFT) of the single-copy orthogroups present in all
  genomes, concatenated and trimmed with trimAl; Panaroo — its core-gene nucleotide alignment
  (`--core-threshold`, default 0.95). Tree with IQ-TREE (ModelFinder + UFBoot) or FastTree (`--tree`), and
  pairwise identity over shared alignment columns.
* **GeneContent**: Jaccard similarity of gene families present (shared / present in either genome × 100;
  genome-specific genes count as families), with distance matrix, UPGMA/NJ trees and heatmap.
* **SpeciesTree_STAG.nwk** (OrthoFinder only): OrthoFinder's species tree from all orthogroup gene trees
  (STAG), rooted with STRIDE.

Other outputs: `Pangenome_summary.txt`, `Pangenome_presence_absence.Rtab` (families × genomes) and
`CoreGenome_alignment.aln`. At least 3 genomes are needed.

## 📄 License

Distributed under the GNU Affero General Public License v3.0 or later (AGPL-3.0-or-later). See `LICENSE` for more information.

_What a time to be alive!_

## 💻 Tech Stack

<div align="center">
<img src="https://img.shields.io/badge/Python3-3776AB?style=for-the-badge&logo=python&logoColor=white" alt="Python3" />
<img src="https://img.shields.io/badge/Conda-44A833?style=for-the-badge&logo=anaconda&logoColor=white" alt="Conda" />
<img src="https://img.shields.io/badge/Snakemake-145374?style=for-the-badge&logo=snake&logoColor=white" alt="Snakemake" />
<img src="https://img.shields.io/badge/Pandas-150458?style=for-the-badge&logo=pandas&logoColor=white" alt="Pandas" />
</div>

---

<div align="center">
Dr Heyu Lin 🧑‍💻 2025
</div>
