# 🧬 GenoDist

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

> 🔬 A Snakemake-based bioinformatics tool for efficiently calculating genomic distances among multiple genomes using diverse metrics, including ANI, AAI, 16S rRNA genes, housekeeping genes, and pan-genome information.

## 📝 STILL IN PROGRESS
- [x] ANI
- [x] AAI
- [x] POCP
- [x] 16S rRNA
- [ ] Housekeeping genes - GTDB
- [ ] Housekeeping genes - Conserved COGs across the tree of life
- [ ] Pan-genome

## 📊 Overview

GenoDist is a versatile bioinformatics software designed to analyze genomic relationships by calculating distances between multiple genomes through various established methods, including ANI, AAI, 16S rRNA phylogeny, housekeeping gene trees, and pan-genome trees. Built with Snakemake, GenoDist offers efficient parallel execution, comprehensive logging, and robust checkpointing, allowing analyses to resume seamlessly from interruption points. This makes GenoDist ideal for high-throughput genomic studies, providing both computational efficiency and ease-of-use.

## 🚀 Features

- **Multiple metrics** 🧮 - Supports ANI, AAI, 16S tree, house-keeping gene tree, pan-genome tree
- **Format Flexibility** 📁 - Works with genomic contigs (DNA) and proteomes (proteins)
- **Visualization Tools** 📈 - Built-in plotting capabilities for distance matrices
- **Parallel Processing** 🔄 - Utilizes available cores for maximum performance
- **Continue from Stopped** 🛑 - Automatically resumes calculations if interrupted

## 🛠️ Installation

GenoDist relies on external tools (BLAST+, DIAMOND, Prodigal, skani, barrnap, MAFFT, trimAl, IQ-TREE, FastTree) from bioconda, so install it into a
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
Re-running the same command resumes an interrupted analysis. Intermediate files are kept in
`output_folder/intermediate/` and logs in `output_folder/logs/`.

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
