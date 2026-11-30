# SPDX-License-Identifier: AGPL-3.0-or-later
"""GenoDist command-line interface."""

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
from genodist.runner import available_cpus, run, snakemake_command, write_config

console = Console(stderr=True)

app = typer.Typer(
    name="genodist",
    help="GenoDist: genomic distances among multiple genomes (ANI, AAI, ...).\n\n"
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
    console.print(f"[bold green]Done[/bold green] in {elapsed}. Results:")
    for r in results:
        console.print(f"  • {output / r}")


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
    _execute(
        ctx, "ani", "dna", found, output, threads, dry_run, verbose,
        summary={"Input": genomes, "Method": method.value},
        results=["ANI_results.tsv", "ANI_matrix.tsv", "ANI_heatmap.pdf"],
        options={"ani_method": method.value},
    )  # fmt: skip


class AaiProgram(str, Enum):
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


@app.command(context_settings=PASSTHROUGH)
def aai(
    ctx: typer.Context,
    output: OutputOpt,
    genomes: Annotated[
        Path | None,
        typer.Option(
            "-g", "--genomes", help="Directory of genome FASTA files (genes predicted with Prodigal).",
            file_okay=False, resolve_path=True, show_default=False,
        ),
    ] = None,
    proteins: Annotated[
        Path | None,
        typer.Option(
            "-p", "--proteins", help="Directory of protein FASTA files.",
            file_okay=False, resolve_path=True, show_default=False,
        ),
    ] = None,
    program: Annotated[
        AaiProgram, typer.Option("--program", help="Protein search program.")
    ] = AaiProgram.blast,
    sensitivity: Annotated[
        DiamondSensitivity, typer.Option("--sensitivity", help="DIAMOND sensitivity mode (only with --program diamond).")
    ] = DiamondSensitivity.very_sensitive,
    min_identity: Annotated[
        float, typer.Option("--min-identity", min=0, max=100, help="Minimum % identity of a hit.")
    ] = 30.0,
    min_coverage: Annotated[
        float, typer.Option("--min-coverage", min=0, max=100, help="Minimum % of the query protein covered by a hit.")
    ] = 70.0,
    evalue: Annotated[float, typer.Option("--evalue", min=0, help="Maximum e-value of a hit.")] = 1e-5,
    ext: ExtOpt = None,
    threads: ThreadsOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
) -> None:
    """Average Amino-acid Identity from reciprocal best hits (blastp or DIAMOND)."""
    if (genomes is None) == (proteins is None):
        _fail("Give exactly one of --genomes or --proteins.")
    try:
        if genomes is not None:
            found, input_type, src = discover(genomes, ext, DNA_EXTS), "dna", genomes
        else:
            found, input_type, src = discover(proteins, ext, PROTEIN_EXTS), "protein", proteins
    except InputError as e:
        _fail(str(e))
    _execute(
        ctx, "aai", input_type, found, output, threads, dry_run, verbose,
        summary={
            "Input": f"{src} ({'proteins' if input_type == 'protein' else 'genomes'})",
            "Program": program.value + (f" ({sensitivity.value})" if program is AaiProgram.diamond else ""),
            "Thresholds": f"identity >= {min_identity}%, coverage >= {min_coverage}%, e-value <= {evalue:g}",
        },
        results=["AAI_results.tsv", "AAI_matrix.tsv", "AAI_heatmap.pdf"],
        options={
            "aai_program": program.value,
            "diamond_sensitivity": sensitivity.value,
            "aai_min_identity": min_identity,
            "aai_min_coverage": min_coverage,
            "aai_evalue": evalue,
        },
    )  # fmt: skip
