# SPDX-License-Identifier: AGPL-3.0-or-later
import pytest
from typer.testing import CliRunner

from genodist import __version__
from genodist.cli import app

cli = CliRunner()


def test_version():
    r = cli.invoke(app, ["--version"])
    assert r.exit_code == 0 and __version__ in r.output


def test_help_lists_commands():
    r = cli.invoke(app, ["--help"])
    assert r.exit_code == 0
    assert all(cmd in r.output for cmd in ("ani", "aai", "pocp"))


def test_ani_requires_genomes(tmp_path):
    r = cli.invoke(app, ["ani", "-o", str(tmp_path)])
    assert r.exit_code == 2


@pytest.mark.parametrize("cmd", ["aai", "pocp"])
def test_protein_commands_need_exactly_one_input(tmp_path, synth_genomes, synth_proteins, cmd):
    r = cli.invoke(app, [cmd, "-o", str(tmp_path)])
    assert r.exit_code == 2 and "exactly one" in r.output
    r = cli.invoke(app, [cmd, "-o", str(tmp_path), "-g", str(synth_genomes), "-p", str(synth_proteins)])
    assert r.exit_code == 2 and "exactly one" in r.output


def test_bad_input_message(tmp_path):
    (tmp_path / "in").mkdir()
    r = cli.invoke(app, ["ani", "-g", str(tmp_path / "in"), "-o", str(tmp_path / "out")])
    assert r.exit_code == 2 and "No FASTA files" in r.output


def test_dry_run_writes_absolute_config(tmp_path, synth_genomes, monkeypatch):
    monkeypatch.chdir(synth_genomes.parent)  # relative input path must be resolved
    out = tmp_path / "out"
    r = cli.invoke(app, ["ani", "-g", "genomes", "-o", str(out), "-t", "1", "-n"])
    assert r.exit_code == 0, r.output
    cfg = (out / "config.yaml").read_text()
    assert str(synth_genomes / "synA.fna") in cfg
    assert (out / ".snakemake").is_dir()  # Snakemake ran in the output dir, not the package dir


def test_passthrough_args(tmp_path, synth_proteins):
    r = cli.invoke(
        app, ["aai", "-p", str(synth_proteins), "-o", str(tmp_path), "-t", "1", "-n", "--", "--forceall"]
    )
    assert r.exit_code == 0, r.output


def test_markers_requires_database(tmp_path, synth_proteins, monkeypatch):
    monkeypatch.delenv("GENODIST_MARKER_DB", raising=False)
    r = cli.invoke(app, ["markers", "-p", str(synth_proteins), "-o", str(tmp_path / "o")])
    assert r.exit_code == 2 and "download markers" in r.output
    (tmp_path / "db").mkdir()
    r = cli.invoke(app, ["markers", "-p", str(synth_proteins), "-o", str(tmp_path / "o"), "--db", str(tmp_path / "db")])
    assert r.exit_code == 2 and "manifest.json" in r.output



def test_unknown_reference(tmp_path, synth_genomes):
    r = cli.invoke(app, ["ani", "-g", str(synth_genomes), "-o", str(tmp_path), "-r", "nope", "-n"])
    assert r.exit_code == 2 and "--reference" in r.output
