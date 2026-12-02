# 🧬 GenoDist

[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)
[![CI](https://github.com/SilentGene/Genodist/actions/workflows/ci.yml/badge.svg)](https://github.com/SilentGene/Genodist/actions/workflows/ci.yml)

> 🔬 Genomic distances and phylogenies among multiple genomes — ANI, AAI, POCP, 16S rRNA, marker-gene and
> pan-genome trees — in one Snakemake-based command-line tool, plus a browser version for small sets.

GenoDist takes a folder of genomes (or proteomes) and computes all-vs-all similarities, distance matrices,
trees and heatmaps. Each method follows a published definition and has been checked against a reference
implementation on real genomes. Runs are parallel, resumable after an interruption, and honour HPC CPU
allocations (PBS/Slurm).

## 📊 Analyses at a glance

| Command | What you get | Input | Method | Validated against |
|---|---|---|---|---|
| `genodist ani` | ANI | genomes | ANIb (BLASTN, 1020-nt fragments) or skani | pyani ANIb: identical (≤ 0.0001) |
| `genodist aai` | AAI | genomes or proteins | reciprocal best hits, BLASTP or DIAMOND | CompareM: ≤ 0.13 AAI |
| `genodist pocp` | POCP | genomes or proteins | Qin et al. 2014, BLASTP or DIAMOND | POCP-nf: identical |
| `genodist 16s` | 16S tree + identities | genomes | barrnap, MAFFT, trimAl, IQ-TREE / FastTree | BLASTN pairwise identities |
| `genodist markers` | marker-gene tree + identities | genomes or proteins | GTDB bac120/ar53, UBCG, COG27/COG25 | GTDB-Tk marker logic (source-checked) |
| `genodist pangenome` | core-genome tree, species tree, gene-content similarity | genomes (or proteins) | OrthoFinder 3 or Panaroo | expected serovar groups in *C. trachomatis* |
| `genodist download markers` | HMM database for `markers` | — | Pfam 33.1, TIGRFAM 15.0, Moody et al. 2022 | — |

Every similarity measure comes with a long table, a matrix, a distance matrix, UPGMA and neighbour-joining
trees and a clustered heatmap. ANI, AAI and POCP add a scatter plot of all pairs and, for small genome sets
or against a chosen reference genome, dot plots, identity profiles and a linear synteny plot.

## 🛠️ Installation

GenoDist relies on external tools from bioconda (BLAST+, DIAMOND, Prodigal, skani, minimap2, barrnap, HMMER, MAFFT,
trimAl, IQ-TREE, FastTree, OrthoFinder, Panaroo), all installed into **one** environment.

**With [pixi](https://pixi.sh)**

```bash
git clone https://github.com/SilentGene/Genodist.git
cd Genodist
pixi install
pixi run genodist --help
```

**With conda / mamba**

```bash
git clone https://github.com/SilentGene/Genodist.git
cd Genodist
conda env create -f environment.yaml
conda activate genodist
genodist --help
```

For marker-gene trees, build the HMM database once (~390 MB download, ~30 MB kept):

```bash
genodist download markers -o markerdb          # or: --from-gtdbtk $GTDBTK_DATA_PATH
export GENODIST_MARKER_DB=$PWD/markerdb         # or pass --db markerdb
```

## 🚀 Quick start

```bash
genodist ani -g genomes/ -o out_ani                        # ANIb (default); -m skani for many genomes
genodist ani -g genomes/ -o out_ani -r MyIsolate           # also plots every genome against MyIsolate
genodist aai -p proteins/ -o out_aai --program diamond     # or -g genomes/ (genes predicted with Prodigal)
genodist pocp -g genomes/ -o out_pocp
genodist 16s -g genomes/ -o out_16s                        # --tree fasttree for speed
genodist markers -s bac120 -g genomes/ -o out_bac120       # bac120 | ar53 | ubcg | cog27 | cog25
genodist pangenome -g genomes/ -o out_pan                  # -m panaroo for strains of one species
```

Each input file is one genome (or one proteome); the file name without its extension is the genome name
(letters, digits, `.`, `_`, `-`).

**Common options**

| Option | Meaning |
|---|---|
| `-o/--output` | output directory |
| `-x/--ext` | input file extension (default: auto-detected, e.g. `fna`/`fa`/`fasta` or `faa`) |
| `-t/--threads` | CPU cores (default: all cores available to the job, honouring PBS/Slurm allocations) |
| `-n/--dry-run` | show the jobs that would run |
| `-v/--verbose` | print the shell command of each job |
| `-- …` | anything after `--` is passed to Snakemake, e.g. `-- --forceall` |

Re-running the same command resumes an interrupted analysis. Intermediate files are kept in
`<output>/intermediate/` and logs in `<output>/logs/`. `aai` and `pocp` run into the same output directory
with the same search settings reuse each other's protein searches.

### Outputs

Every similarity measure `<M>` (`ANI`, `AAI`, `POCP`, `16S`, `bac120`, `ar53`, `UBCG`, `COG27`, `COG25`,
`CoreGenome`, `GeneContent`) is reported as:

| File | Content |
|---|---|
| `<M>_results.tsv` | every genome pair, with measure-specific details |
| `<M>_matrix.tsv` | square similarity matrix (rows = genome1/query, columns = genome2/reference); `NA` = not estimated |
| `<M>_distance.tsv` | 100 − similarity, symmetrised (mean of both directions for ANIb); missing pairs get the largest observed distance |
| `<M>_UPGMA.nwk`, `<M>_NJ.nwk` | UPGMA and neighbour-joining trees from the distance matrix (Newick) |
| `<M>_heatmap.pdf`, `.png` | heatmap ordered by UPGMA clustering; values written in the cells for up to 30 genomes |

### Comparison plots (ANI, AAI, POCP)

Made for any number of genomes:

| File | Content |
|---|---|
| `ANI_scatter` | ANI against AF for every ordered pair, with the 95% ANI / 60% AF species guides |
| `AAI_scatter` | AAI against the orthologous fraction for every pair |
| `POCP_scatter` | POCP against the proteome size ratio (smaller / larger) for every pair, with the 50% genus guide; POCP tends to be lower for proteomes of very different size |
| `ANI_clusters.tsv`, `POCP_clusters.tsv` | genomes grouped at 95% ANI (species) / 50% POCP (genus): the UPGMA tree cut at that similarity (average linkage, as dRep) |

Pairwise plots, in `plots/<M>/` (PDF and PNG). Controlled by `--synteny auto|always|never` and
`-r/--reference`:

* `auto` (default): every pair when there are **at most 6 genomes**; otherwise none, unless a reference is given;
* `-r NAME`: every other genome against `NAME` (number of plots grows linearly with the number of genomes);
  the linear plot shows `NAME` and its 5 most similar genomes;
* `always`: every pair, whatever the number of genomes (N × (N − 1) / 2 dot plots); `never`: none.

| Plot | Content |
|---|---|
| `dotplot/<query>_vs_<reference>` | reference on x, query on y; blue = same orientation, orange = inverted. Shows rearrangements, inversions, insertions and deletions. The subtitle gives the coverage of both genomes used for the metric (AF1/AF2, OF1/OF2 or conserved_frac1/2) |
| `profile/<reference>` (ANI only) | identity of every other genome along the reference, in windows (~500 per genome); gaps = not aligned |
| `linear` | genomes as horizontal bars in UPGMA order, with blocks of matching sequence between neighbours (darker = higher identity) |

The alignments come from the analyses themselves wherever possible:

* **ANIb**: the hit of each 1020-nt fragment used for ANI (no extra computation).
* **skani**: skani reports no coordinates, so the plotted pairs are aligned with
  [minimap2](https://github.com/lh3/minimap2) (`-x asm20`). minimap2 finds little below ~85% ANI; use ANIb
  (or AAI) plots for more distant genomes.
* **AAI / POCP**: orthologs (reciprocal best hits with the AAI thresholds, also in POCP runs) placed at their
  gene coordinates. Protein-level synteny still shows conserved gene order between genera, where nucleotide
  alignments find almost nothing. Coordinates come from Prodigal; protein input (`-p`) is plotted only if its
  headers are in Prodigal format (`>contig_N # start # end # strand # ...`).

Contigs of draft genomes are ordered by where they match the reference (contigs are not reverse-complemented).

## 📖 Methods

### ANI

| `--method` | Description |
|---|---|
| `anib` (default) | ANIb as defined by Goris et al. (2007) and implemented in JSpecies/pyani: the query genome is cut into consecutive 1020-nt fragments (tails kept) and searched with BLASTN against the reference; fragments aligning over > 70% of their length with > 30% identity (recalculated over the whole fragment) are kept, and ANI is the mean identity of their best hits. Directional: A→B and B→A are both reported. |
| `skani` | [skani](https://github.com/bluenote-1577/skani) (Shaw & Yu 2023). Much faster, suited to hundreds of genomes; symmetric. Pairs below ~80% ANI are not estimated and are reported as `NA`. |

`ANI_results.tsv`: genome1, genome2, ANI, AF (% of genome1 aligned to genome2), AF1 (= AF) and AF2
(% of genome2 aligned to genome1, from the reverse direction), so that each row shows the coverage of both
genomes. skani's AF is defined differently from ANIb's and is much lower for distant pairs.

### AAI

Reciprocal best hits (RBH), following [CompareM](https://github.com/dparks1134/CompareM): for each protein,
the hit with the highest bitscore that passes `--min-identity` (default 30%), `--min-coverage` (default 70%
of the query protein span) and `--evalue` (default 1e-5) is its best hit; two proteins are orthologs if each
is the other's best hit. AAI is the mean identity of all orthologs (averaged over both search directions).
Searches use BLASTP (`--program blast`, default) or DIAMOND (`--program diamond`, default sensitivity
`very-sensitive`, chosen because it is closest to BLASTP: +0.07 AAI on average, at half the run time).

`AAI_results.tsv`: AAI, SD, orthologs, proteins1, proteins2, OF = orthologs / min(proteins1, proteins2) × 100,
OF1 and OF2 = orthologs / proteins1 (proteins2) × 100, the share of each proteome that has an ortholog.

### POCP

Qin et al. (2014, *J Bacteriol*): a protein is *conserved* if it has a hit in the other genome with e-value
< 1e-5, identity > 40% and an alignable region > 50% of its length; POCP = (C1 + C2) / (T1 + T2) × 100
(C = conserved, T = total proteins). ~50% was proposed as a genus boundary. As in
[POCP-nf](https://github.com/hoelzer/pocp), the alignable region is the alignment length relative to the
query length, so results are directly comparable with POCP-nf. `--program diamond` is available for speed
(< 1 POCP point from BLASTP on the test genomes).

`POCP_results.tsv`: POCP, conserved1, conserved2, proteins1, proteins2, conserved_frac1 and conserved_frac2
= conserved1 / proteins1 (conserved2 / proteins2) × 100.

### 16S rRNA

16S genes are predicted with [barrnap](https://github.com/tseemann/barrnap) (`--kingdom bac|arc`) and the
**longest copy** of each genome is used; genomes without a 16S gene, or whose longest copy is shorter than
`--min-length` (default 1000 bp), are reported and excluded. Sequences are aligned with MAFFT (`--auto`),
trimmed with trimAl (`-automated1`), and a tree is built with IQ-TREE (ModelFinder + 1000 ultrafast
bootstraps) or FastTree (GTR+Γ) via `--tree`. Pairwise identities come from the untrimmed alignment over the
overlapping region (internal gaps count as differences). Extra outputs: `16S_summary.tsv` (copies, length,
location, used/excluded), `16S_sequences.fna`, `16S_alignment.fasta`, `16S_<tree>.nwk`.

### Marker-gene trees

| `--set` | Markers | Models | Search cutoff |
|---|---|---|---|
| `bac120`, `ar53` | GTDB bacterial (120) / archaeal (53) markers, as defined in GTDB-Tk | Pfam 33.1 + TIGRFAM 15.0 | TIGRFAM `--cut_nc`, Pfam `--cut_ga` (as GTDB-Tk) |
| `ubcg` | 92 UBCG genes (Na et al. 2018) | the TIGRFAM (or Pfam) model listed for each gene by EzBioCloud | as above |
| `cog27` | 27 top-ranked vertically evolving markers of Moody et al. (2022, *eLife*), Bacteria + Archaea | built with hmmbuild from the authors' curated sequences (figshare, CC BY 4.0) | `-E 1e-5` (as the paper) |
| `cog25` | the authors' 25-marker set: `cog27` without COG0480 (EF-G, paralogous in Bacteria) and COG5257 (eIF-2γ, absent from Bacteria, where it hits EF-Tu) — **use this for bacteria-only data** | as `cog27` | as `cog27` |

`genodist download markers -o DIR` streams Pfam 33.1 and TIGRFAM 15.0 keeping only the models needed, and
reads just the 27 curated sequence files from the Moody et al. figshare archive (HTTP range requests) to
build the COG profiles; `--from-gtdbtk $GTDBTK_DATA_PATH` takes Pfam/TIGRFAM models from an existing
GTDB-Tk installation instead.

Each protein is assigned to the marker it scores best against. Markers found in several copies: for
`bac120`/`ar53` the marker is used only if all copies are identical and is otherwise treated as missing (as
GTDB-Tk); other sets use the best-scoring copy. Markers are aligned to their HMM with `hmmalign` (match
columns only) and concatenated (missing markers as gaps); genomes with fewer than `--min-completeness`
(default 50%) of the markers are excluded. Trees: IQ-TREE (ModelFinder over LG/WAG/JTT + UFBoot) or
FastTree (LG+Γ). Pairwise identities are computed over shared alignment columns.

This reproduces the marker *sets*, not the full GTDB-Tk or UBCG pipelines: the concatenated alignment is
**not masked** with GTDB's canonical mask and contains only your genomes (no GTDB reference sequences, no
taxonomy assignment); there is no UBCG gene-support index. Extra outputs: `<S>_summary.tsv`
(completeness), `<S>_markers.tsv` (copies of every marker; `*` = excluded multi-copy marker),
`<S>_alignment.faa`, `<S>_<tree>.nwk`.

### Pan-genome

| `--method` | Use for | Gene families |
|---|---|---|
| `orthofinder` (default) | anything from strains of a species to different families | [OrthoFinder 3](https://github.com/OrthoFinder/OrthoFinder) orthogroups (DIAMOND all-vs-all, length/distance-normalised scores, MCL; no fixed identity cut-off) |
| `panaroo` | strains of **one species** | [Panaroo](https://github.com/gtonkinhill/panaroo) (`--clean-mode`, default `strict`); corrects fragmented / missing / contaminating gene calls, so presence/absence between strains is more reliable |

Panaroo clusters at high identity, so genomes of different species share few or no core genes: GenoDist
warns below 50 core genes and stops with an explanation when there are none (on the test data, five
*Chlamydia* species gave 9 Panaroo core genes but 563 single-copy orthogroups with OrthoFinder).

* **CoreGenome**: OrthoFinder — single-copy orthogroups present in all genomes, aligned (MAFFT),
  concatenated and trimmed (trimAl); Panaroo — its core-gene nucleotide alignment (`--core-threshold`,
  default 0.95). Tree with IQ-TREE or FastTree, plus pairwise identity.
* **GeneContent**: Jaccard similarity of gene families (shared / present in either genome × 100;
  genome-specific genes count as families).
* **SpeciesTree_STAG.nwk** (OrthoFinder only): species tree from all orthogroup gene trees (STAG), rooted
  with STRIDE.

Extra outputs: `Pangenome_summary.txt`, `Pangenome_presence_absence.Rtab`, `CoreGenome_alignment.aln`,
`CoreGenome_<tree>.nwk`. At least 3 genomes are needed.

## 🌐 Web version

ANI, AAI and POCP can also be computed **in your browser**, with nothing to install and without uploading
your sequences: see [`web_tool/`](web_tool/) (deployed with GitHub Pages). It runs the same code as the
command-line tool — BLAST+/DIAMOND compiled to WebAssembly and GenoDist's Python code in Pyodide — and gives
identical results on the test genomes. It is meant for small sets (up to ~10–20 bacterial genomes).
It draws the same plots (scatter plots, dot plots, identity profiles, linear synteny) for any genome chosen
as reference.

## 🧪 Development and tests

```bash
pixi run test                      # unit tests + end-to-end runs on synthetic genomes (~3 min)
pixi run fetch-testdata            # download the real test genomes from NCBI
GENODIST_REALDATA=1 GENODIST_MARKER_DB=markerdb pixi run pytest -m realdata   # regression tests (~15 min)
```

The real-data tests compare GenoDist with reference results stored in `tests/data/expected/` (pyani,
CompareM, POCP-nf) on six Chlamydiales genomes and five *C. trachomatis* strains.

## 📚 Citing

If you use GenoDist, please also cite the methods and tools behind the analyses you ran:

* **ANI** — Goris et al. 2007 (ANIb); Pritchard et al. 2016 (pyani); Shaw & Yu 2023 (skani)
* **AAI** — Konstantinidis & Tiedje 2005; CompareM (D. Parks)
* **POCP** — Qin et al. 2014; POCP-nf (M. Hölzer)
* **16S** — barrnap (T. Seemann); MAFFT (Katoh & Standley 2013); trimAl (Capella-Gutiérrez et al. 2009)
* **Marker genes** — GTDB-Tk (Chaumeil et al. 2022); UBCG (Na et al. 2018); Moody et al. 2022;
  Pfam; TIGRFAMs; HMMER (Eddy 2011)
* **Pan-genome** — OrthoFinder (Emms & Kelly); Panaroo (Tonkin-Hill et al. 2020)
* **Comparison plots** — minimap2 (Li 2018), for skani runs
* **Common** — BLAST+ (Camacho et al. 2009); DIAMOND (Buchfink et al. 2021); Prodigal (Hyatt et al. 2010);
  IQ-TREE (Minh et al. 2020); FastTree 2 (Price et al. 2010); Snakemake (Mölder et al. 2021)

## 📄 License

Distributed under the GNU Affero General Public License v3.0 or later (AGPL-3.0-or-later). See `LICENSE`.

_What a time to be alive!_

---

<div align="center">
Dr Heyu Lin 🧑‍💻 2025–2026
</div>
