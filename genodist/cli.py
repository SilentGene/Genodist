# SPDX-License-Identifier: AGPL-3.0-or-later
"""GenoDist command-line interface."""

import json
import os
import shlex
import time
from enum import Enum
from pathlib import Path
from typing import Annotated

import typer
from rich.console import Console
from rich.table import Table

from genodist import __version__
from genodist.inputs import DNA_EXTS, PROTEIN_EXTS, InputError, discover
from genodist.core.synteny import SYNTENY_MAX_GENOMES, module_plan, plot_outputs, summary_outputs
from genodist.core.tree import output_files
from genodist.runner import available_cpus, run, snakemake_command, write_config

console = Console(stderr=True)

app = typer.Typer(
    name="genodist",
    help="GenoDist: genomic distances among multiple genomes (ANI, AAI, POCP, 16S rRNA, marker-gene and pan-genome trees).\n\n"
    "Extra Snakemake options can be passed after '--', e.g. [bold]genodist ani ... -- --forceall[/bold]",
    no_args_is_help=True,
    add_completion=False,
    rich_markup_mode="rich",
    context_settings={"help_option_names": ["-h", "--help"]},
)

PASSTHROUGH = {"allow_extra_args": True}

# ---------------------------------------------------------------- options ---
OutputOpt = Annotated[Path, typer.Option("-o", "--output", help="Output directory.", resolve_path=True)]
ExtOpt = Annotated[
    str | None,
    typer.Option("-x", "--ext", help="Input file extension (default: auto-detect).", show_default=False),
]
ThreadsOpt = Annotated[
    int | None,
    typer.Option("-t", "--threads", min=1, help="Number of CPU cores [default: all available].", show_default=False),
]
DryRunOpt = Annotated[bool, typer.Option("-n", "--dry-run", help="Only show what would be run.")]
VerboseOpt = Annotated[bool, typer.Option("-v", "--verbose", help="Print shell commands of each job.")]
GenomeDirOpt = Annotated[
    Path,
    typer.Option("-g", "--genomes", help="Directory of genome FASTA files (DNA).", file_okay=False, resolve_path=True),
]


def _version_callback(value: bool) -> None:
    if value:
        print(f"genodist {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: Annotated[
        bool | None,
        typer.Option("--version", "-V", callback=_version_callback, is_eager=True, help="Show version and exit."),
    ] = None,
) -> None:
    pass


# ---------------------------------------------------------------- helpers ---
def _fail(msg: str) -> None:
    console.print(f"[bold red]Error:[/bold red] {msg}")
    raise typer.Exit(2)


def _summary(title: str, rows: dict[str, object]) -> None:
    table = Table(title=title, show_header=False, title_justify="left", title_style="bold cyan")
    table.add_column(style="bold")
    table.add_column()
    for k, v in rows.items():
        table.add_row(k, str(v))
    console.print(table)


_DESCRIPTIONS = {
    "summary.tsv": "per-genome copies / completeness and which genomes were used",
    "summary.txt": "pan-genome summary (gene families, core genes)",
    "presence_absence.Rtab": "gene family presence/absence matrix",
    "alignment.aln": "core-genome alignment",
    "STAG.nwk": "OrthoFinder species tree (STAG, rooted with STRIDE)",
    "markers.tsv": "copies of every marker in every genome",
    "alignment.faa": "concatenated marker alignment (match columns)",
    "sequences.fna": "longest 16S rRNA copy of each genome",
    "alignment.fasta": "MAFFT alignment (untrimmed)",
    "iqtree.nwk": "maximum-likelihood tree (IQ-TREE, UFBoot support)",
    "fasttree.nwk": "approximate ML tree (FastTree)",
    "results.tsv": "all pairs, long format",
    "matrix.tsv": "similarity matrix (rows = genome1)",
    "distance.tsv": "100 - similarity, symmetrised",
    "UPGMA.nwk": "UPGMA tree (Newick)",
    "NJ.nwk": "neighbour-joining tree (Newick)",
    "heatmap.pdf": "clustered heatmap",
    "heatmap.png": "clustered heatmap",
    "clusters.tsv": "genome clusters at the species/genus threshold",
    "scatter.pdf": "scatter plot of all pairs",
    "scatter.png": "scatter plot of all pairs",
}


def _describe(filename: str) -> str:
    if filename.startswith("plots/"):
        return "dot plots, identity profiles and linear synteny plot"
    return _DESCRIPTIONS.get(filename.split("_", 1)[-1], "")


def _format_seconds(sec: float) -> str:
    h, rem = divmod(int(sec), 3600)
    m, s = divmod(rem, 60)
    return f"{h}h {m}m {s}s" if h else f"{m}m {s}s" if m else f"{sec:.1f}s"


def _execute(
    ctx: typer.Context,
    mode: str,
    input_type: str,
    genomes: dict[str, Path],
    output: Path,
    threads: int | None,
    dry_run: bool,
    verbose: bool,
    summary: dict[str, object],
    results: list[str],
    options: dict[str, object] | None = None,
) -> None:
    threads = threads or available_cpus()
    config = {
        "mode": mode,
        "input_type": input_type,
        **(options or {}),
        "genomes": {name: str(path) for name, path in genomes.items()},
    }
    _summary(
        f"GenoDist {__version__} — {mode.upper()}",
        {**summary, "Genomes": len(genomes), "Output": output, "Threads": threads},
    )
    config_file = write_config(output, config)
    cmd = snakemake_command(config_file, output, threads, dry_run, verbose, ctx.args)
    if verbose:
        console.print(f"[dim]$ {shlex.join(cmd)}[/dim]")

    start = time.time()
    rc = run(cmd)
    elapsed = _format_seconds(time.time() - start)
    if rc != 0:
        console.print(
            f"[bold red]Workflow failed[/bold red] (exit code {rc}) after {elapsed}. "
            f"See the Snakemake messages above and logs in {output / 'logs'}."
        )
        raise typer.Exit(rc)
    if dry_run:
        console.print(f"[bold green]Dry run finished.[/bold green] Config written to {config_file}")
        return
    console.print(f"[bold green]Done[/bold green] in {elapsed}. Results in [bold]{output}[/bold]:")
    table = Table(show_header=False, box=None, padding=(0, 2))
    for r in results:
        table.add_row(f"  {r}", f"[dim]{_describe(r)}[/dim]")
    console.print(table)


# ----------------------------------------------------- comparison plots ---
class SyntenyPolicy(str, Enum):
    auto = "auto"
    always = "always"
    never = "never"


SyntenyOpt = Annotated[
    SyntenyPolicy,
    typer.Option(
        "--synteny",
        help=f"Dot plots, identity profiles and linear synteny plot: [bold]auto[/bold] = for up to "
        f"{SYNTENY_MAX_GENOMES} genomes or with --reference; [bold]always[/bold]: every pair; [bold]never[/bold].",
    ),
]
ReferenceOpt = Annotated[
    str | None,
    typer.Option(
        "-r", "--reference", help="Reference genome (name) for the synteny plots: every other genome is compared "
        f"with it, and the linear plot shows it with its {SYNTENY_MAX_GENOMES - 1} closest genomes.",
        show_default=False,
    ),
]  # fmt: skip


def _plots(mode: str, input_type: str, found: dict, policy: SyntenyPolicy, reference: str | None) -> tuple:
    """(summary text, result files, config options) of the comparison plots."""
    if reference is not None and reference not in found:
        _fail(f"--reference {reference!r} is not one of the input genomes: {', '.join(sorted(found)[:10])} ...")
    plan = module_plan(mode, input_type, found, policy.value, reference)
    metric = mode.upper()
    files = summary_outputs(metric) + ([f"plots/{metric}/"] if plot_outputs(metric, plan) else [])
    return plan.note, files, {"synteny": policy.value, "synteny_reference": reference}


# --------------------------------------------------------------- commands ---
class AniMethod(str, Enum):
    anib = "anib"
    skani = "skani"


@app.command(context_settings=PASSTHROUGH)
def ani(
    ctx: typer.Context,
    genomes: GenomeDirOpt,
    output: OutputOpt,
    method: Annotated[
        AniMethod,
        typer.Option(
            "-m", "--method",
            help="[bold]anib[/bold]: standard ANIb (blastn, 1020 nt fragments; Goris et al. 2007). "
            "[bold]skani[/bold]: fast, for many genomes; pairs below ~80% ANI are reported as NA.",
        ),
    ] = AniMethod.anib,
    synteny: SyntenyOpt = SyntenyPolicy.auto,
    reference: ReferenceOpt = None,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Average Nucleotide Identity between all genome pairs (ANIb or skani)."""
    try:
        found = discover(genomes, ext, DNA_EXTS)
    except InputError as e:
        _fail(str(e))
    note, plot_files, plot_options = _plots("ani", "dna", found, synteny, reference)
    if method is AniMethod.skani and plot_files[-1].startswith("plots/"):
        note += " (minimap2 alignments)"
    _execute(
        ctx, "ani", "dna", found, output, threads, dry_run, verbose,
        summary={"Input": genomes, "Method": method.value, "Synteny plots": note},
        results=output_files("ANI") + plot_files,
        options={"ani_method": method.value, **plot_options},
    )  # fmt: skip


class SearchProgram(str, Enum):
    blast = "blast"
    diamond = "diamond"


class DiamondSensitivity(str, Enum):
    default = "default"
    fast = "fast"
    mid_sensitive = "mid-sensitive"
    sensitive = "sensitive"
    more_sensitive = "more-sensitive"
    very_sensitive = "very-sensitive"
    ultra_sensitive = "ultra-sensitive"


# Options shared by the protein-based commands (aai, pocp)
ProteinGenomesOpt = Annotated[
    Path | None,
    typer.Option(
        "-g", "--genomes", help="Directory of genome FASTA files (genes predicted with Prodigal).",
        file_okay=False, resolve_path=True, show_default=False,
    ),
]  # fmt: skip
ProteinsOpt = Annotated[
    Path | None,
    typer.Option(
        "-p", "--proteins", help="Directory of protein FASTA files.",
        file_okay=False, resolve_path=True, show_default=False,
    ),
]  # fmt: skip
ProgramOpt = Annotated[SearchProgram, typer.Option("--program", help="Protein search program.")]
SensitivityOpt = Annotated[
    DiamondSensitivity, typer.Option("--sensitivity", help="DIAMOND sensitivity mode (only with --program diamond).")
]
MinIdentityOpt = Annotated[float, typer.Option("--min-identity", min=0, max=100, help="Minimum % identity of a hit.")]
MinCoverageOpt = Annotated[
    float, typer.Option("--min-coverage", min=0, max=100, help="Minimum % of the query protein covered by a hit.")
]
EvalueOpt = Annotated[float, typer.Option("--evalue", min=0, help="Maximum e-value of a hit.")]


def _protein_inputs(genomes: Path | None, proteins: Path | None, ext: str | None) -> tuple[dict, str, str]:
    """Resolve -g/-p into (genomes found, input_type, description)."""
    if (genomes is None) == (proteins is None):
        _fail("Give exactly one of --genomes or --proteins.")
    try:
        if genomes is not None:
            return discover(genomes, ext, DNA_EXTS), "dna", f"{genomes} (genomes)"
        return discover(proteins, ext, PROTEIN_EXTS), "protein", f"{proteins} (proteins)"
    except InputError as e:
        _fail(str(e))
        raise  # unreachable; keeps type checkers happy


def _search_summary(program: SearchProgram, sensitivity: DiamondSensitivity) -> str:
    return program.value + (f" ({sensitivity.value})" if program is SearchProgram.diamond else "")


@app.command(context_settings=PASSTHROUGH)
def aai(
    ctx: typer.Context,
    output: OutputOpt,
    genomes: ProteinGenomesOpt = None,
    proteins: ProteinsOpt = None,
    program: ProgramOpt = SearchProgram.blast,
    sensitivity: SensitivityOpt = DiamondSensitivity.very_sensitive,
    min_identity: MinIdentityOpt = 30.0,
    min_coverage: MinCoverageOpt = 70.0,
    evalue: EvalueOpt = 1e-5,
    synteny: SyntenyOpt = SyntenyPolicy.auto,
    reference: ReferenceOpt = None,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Average Amino-acid Identity from reciprocal best hits (CompareM-style; blastp or DIAMOND)."""
    found, input_type, src = _protein_inputs(genomes, proteins, ext)
    note, plot_files, plot_options = _plots("aai", input_type, found, synteny, reference)
    _execute(
        ctx, "aai", input_type, found, output, threads, dry_run, verbose,
        summary={
            "Input": src,
            "Program": _search_summary(program, sensitivity),
            "Thresholds": f"identity >= {min_identity}%, coverage >= {min_coverage}%, e-value <= {evalue:g}",
            "Synteny plots": note,
        },
        results=output_files("AAI") + plot_files,
        options={
            **plot_options,
            "search_program": program.value,
            "diamond_sensitivity": sensitivity.value,
            "search_evalue": evalue,
            "aai_min_identity": min_identity,
            "aai_min_coverage": min_coverage,
        },
    )  # fmt: skip


@app.command(context_settings=PASSTHROUGH)
def pocp(
    ctx: typer.Context,
    output: OutputOpt,
    genomes: ProteinGenomesOpt = None,
    proteins: ProteinsOpt = None,
    program: ProgramOpt = SearchProgram.blast,
    sensitivity: SensitivityOpt = DiamondSensitivity.very_sensitive,
    min_identity: Annotated[
        float, typer.Option("--min-identity", min=0, max=100, help="A hit must have identity > this %.")
    ] = 40.0,
    min_coverage: Annotated[
        float,
        typer.Option(
            "--min-coverage", min=0, max=100, help="A hit's alignment length must be > this % of the query length."
        ),
    ] = 50.0,
    evalue: Annotated[float, typer.Option("--evalue", min=0, help="A hit must have e-value < this.")] = 1e-5,
    synteny: SyntenyOpt = SyntenyPolicy.auto,
    reference: ReferenceOpt = None,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Percentage Of Conserved Proteins (Qin et al. 2014; ~50% suggests the genus boundary)."""
    found, input_type, src = _protein_inputs(genomes, proteins, ext)
    note, plot_files, plot_options = _plots("pocp", input_type, found, synteny, reference)
    _execute(
        ctx, "pocp", input_type, found, output, threads, dry_run, verbose,
        summary={
            "Input": src,
            "Program": _search_summary(program, sensitivity),
            "Thresholds": f"identity > {min_identity}%, coverage > {min_coverage}%, e-value < {evalue:g}",
            "Synteny plots": note,
        },
        results=output_files("POCP") + plot_files,
        options={
            **plot_options,
            "search_program": program.value,
            "diamond_sensitivity": sensitivity.value,
            "search_evalue": evalue,
            "pocp_min_identity": min_identity,
            "pocp_min_coverage": min_coverage,
            "pocp_max_evalue": evalue,
        },
    )  # fmt: skip


class TreeProgram(str, Enum):
    iqtree = "iqtree"
    fasttree = "fasttree"


class Kingdom(str, Enum):
    bac = "bac"
    arc = "arc"


@app.command(name="16s", context_settings=PASSTHROUGH)
def tree16s(
    ctx: typer.Context,
    genomes: GenomeDirOpt,
    output: OutputOpt,
    tree: Annotated[
        TreeProgram,
        typer.Option("--tree", help="[bold]iqtree[/bold]: ML with ModelFinder + UFBoot. [bold]fasttree[/bold]: faster, GTR+G."),
    ] = TreeProgram.iqtree,
    kingdom: Annotated[Kingdom, typer.Option("--kingdom", help="barrnap rRNA models: bacteria or archaea.")] = Kingdom.bac,
    min_length: Annotated[
        int, typer.Option("--min-length", min=1, help="Exclude genomes whose longest 16S copy is shorter (bp).")
    ] = 1000,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """16S rRNA tree and pairwise identities (barrnap, longest copy per genome, MAFFT, trimAl)."""
    try:
        found = discover(genomes, ext, DNA_EXTS)
    except InputError as e:
        _fail(str(e))
    _execute(
        ctx, "16s", "dna", found, output, threads, dry_run, verbose,
        summary={"Input": genomes, "Tree": tree.value, "barrnap kingdom": kingdom.value, "Min. 16S length": min_length},
        results=["16S_summary.tsv", "16S_sequences.fna", "16S_alignment.fasta", f"16S_{tree.value}.nwk", *output_files("16S")],
        options={"tree_program": tree.value, "rrna_kingdom": kingdom.value, "rrna_min_length": min_length},
    )  # fmt: skip


class MarkerSet(str, Enum):
    bac120 = "bac120"
    ar53 = "ar53"
    ubcg = "ubcg"
    cog27 = "cog27"
    cog25 = "cog25"


@app.command(context_settings=PASSTHROUGH)
def markers(
    ctx: typer.Context,
    output: OutputOpt,
    db: Annotated[
        Path | None,
        typer.Option(
            "--db", help="Marker database from [bold]genodist download markers[/bold] "
            "[default: $GENODIST_MARKER_DB].", file_okay=False, resolve_path=True, show_default=False,
        ),
    ] = None,
    marker_set: Annotated[
        MarkerSet,
        typer.Option(
            "-s", "--set", help="bac120 / ar53: GTDB bacterial / archaeal markers; ubcg: 92 UBCG genes; "
            "cog27 / cog25: vertically evolving markers of Moody et al. 2022 (cog25 drops COG0480 and COG5257; "
            "use it for bacteria-only data).",
        ),
    ] = MarkerSet.bac120,
    genomes: ProteinGenomesOpt = None,
    proteins: ProteinsOpt = None,
    tree: Annotated[
        TreeProgram,
        typer.Option("--tree", help="[bold]iqtree[/bold]: ML with ModelFinder + UFBoot. [bold]fasttree[/bold]: faster, LG+G."),
    ] = TreeProgram.iqtree,
    min_completeness: Annotated[
        float, typer.Option("--min-completeness", min=0, max=100, help="Exclude genomes with fewer markers (%).")
    ] = 50.0,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Concatenated marker-gene tree (GTDB bac120/ar53, UBCG, COG27/COG25) and pairwise marker identities."""
    db = db or (Path(os.environ["GENODIST_MARKER_DB"]).resolve() if os.environ.get("GENODIST_MARKER_DB") else None)
    if db is None:
        _fail("No marker database: pass --db or set GENODIST_MARKER_DB. Create one with `genodist download markers -o DIR`.")
    manifest = db / "manifest.json"
    if not manifest.is_file():
        _fail(f"{db} is not a GenoDist marker database (no manifest.json). Create one with `genodist download markers -o {db}`.")
    available = json.loads(manifest.read_text()).get("models", {})
    from genodist.core.marker_sets import MARKER_SETS, SET_METRIC

    missing = [m.id for m in MARKER_SETS[marker_set.value] if m.id not in available.get(m.source, {})]
    if missing:
        _fail(f"{len(missing)} models of set {marker_set.value} are missing from {db}: {', '.join(missing[:10])} ...")
    found, input_type, src = _protein_inputs(genomes, proteins, ext)
    metric = SET_METRIC[marker_set.value]
    _execute(
        ctx, "markers", input_type, found, output, threads, dry_run, verbose,
        summary={"Input": src, "Marker set": marker_set.value, "Database": db, "Tree": tree.value,
                 "Min. completeness": f"{min_completeness:g}%"},
        results=[f"{metric}_summary.tsv", f"{metric}_markers.tsv", f"{metric}_alignment.faa",
                 f"{metric}_{tree.value}.nwk", *output_files(metric)],
        options={"marker_set": marker_set.value, "marker_db": str(db), "tree_program": tree.value,
                 "min_completeness": min_completeness},
    )  # fmt: skip


class PangenomeMethod(str, Enum):
    orthofinder = "orthofinder"
    panaroo = "panaroo"


class CleanMode(str, Enum):
    strict = "strict"
    moderate = "moderate"
    sensitive = "sensitive"


@app.command(context_settings=PASSTHROUGH)
def pangenome(
    ctx: typer.Context,
    output: OutputOpt,
    genomes: ProteinGenomesOpt = None,
    proteins: ProteinsOpt = None,
    method: Annotated[
        PangenomeMethod,
        typer.Option(
            "-m", "--method",
            help="[bold]orthofinder[/bold]: OrthoFinder 3, from strains to different families (default). "
            "[bold]panaroo[/bold]: genomes of one species; corrects annotation errors; needs --genomes.",
        ),
    ] = PangenomeMethod.orthofinder,
    tree: Annotated[
        TreeProgram,
        typer.Option("--tree", help="Core-genome tree: [bold]iqtree[/bold] (ModelFinder + UFBoot) or [bold]fasttree[/bold]."),
    ] = TreeProgram.iqtree,
    clean_mode: Annotated[
        CleanMode, typer.Option("--clean-mode", help="Panaroo only: stringency of graph cleaning.")
    ] = CleanMode.strict,
    core_threshold: Annotated[
        float, typer.Option("--core-threshold", min=0.5, max=1.0, help="Panaroo only: fraction of genomes a core gene is in.")
    ] = 0.95,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Pan-genome: core-genome tree, gene-content (presence/absence) similarity, and (OrthoFinder) species tree."""
    found, input_type, src = _protein_inputs(genomes, proteins, ext)
    if method is PangenomeMethod.panaroo and input_type != "dna":
        _fail("Panaroo needs genome sequences: use --genomes, or --method orthofinder with proteins.")
    if len(found) < 3:
        _fail("The pan-genome workflow needs at least 3 genomes.")
    summary = {"Input": src, "Method": method.value, "Tree": tree.value}
    if method is PangenomeMethod.panaroo:
        summary |= {"Panaroo clean mode": clean_mode.value, "Core threshold": core_threshold}
    results = ["Pangenome_summary.txt", "Pangenome_presence_absence.Rtab", "CoreGenome_alignment.aln",
               f"CoreGenome_{tree.value}.nwk"]  # fmt: skip
    if method is PangenomeMethod.orthofinder:
        results.append("SpeciesTree_STAG.nwk")
    _execute(
        ctx, "pangenome", input_type, found, output, threads, dry_run, verbose,
        summary=summary,
        results=[*results, *output_files("CoreGenome"), *output_files("GeneContent")],
        options={"pangenome_method": method.value, "panaroo_clean_mode": clean_mode.value,
                 "core_threshold": core_threshold, "tree_program": tree.value},
    )  # fmt: skip


# --------------------------------------------------------------- download ---
download_app = typer.Typer(help="Download reference data.", no_args_is_help=True)
app.add_typer(download_app, name="download")


@download_app.command("markers")
def download_markers(
    output: Annotated[Path, typer.Option("-o", "--output", help="Database directory to create.", resolve_path=True)],
    from_gtdbtk: Annotated[
        Path | None,
        typer.Option(
            "--from-gtdbtk", help="Take Pfam/TIGRFAM models from an existing GTDB-Tk data directory instead of "
            "downloading them (GTDBTK_DATA_PATH).", file_okay=False, exists=True, resolve_path=True, show_default=False,
        ),
    ] = None,
    threads: ThreadsOpt = None,
) -> None:
    """Build the marker-gene HMM database for [bold]genodist markers[/bold] (GTDB bac120/ar53, UBCG, COG27/25).

    Downloads Pfam 33.1 and TIGRFAM 15.0 (~390 MB, filtered on the fly to the ~190 models needed) and
    builds the COG27 profiles from Moody et al. (2022). The resulting directory is a few MB.
    """
    from genodist.download import DownloadError, build_marker_db

    start = time.time()
    try:
        manifest = build_marker_db(output, lambda m: console.print(f"[dim]{m}[/dim]"), from_gtdbtk, threads or 4)
    except DownloadError as e:
        _fail(str(e))
    counts = ", ".join(f"{src} {len(models)}" for src, models in manifest["models"].items())
    console.print(f"[bold green]Marker database ready[/bold green] in {_format_seconds(time.time() - start)}: {output}")
    console.print(f"  models: {counts}")
    console.print(f"  use it with: genodist markers --db {output} ...")

