# SPDX-License-Identifier: AGPL-3.0-or-later
"""End-to-end runs of the Snakemake workflow on the synthetic genomes (~1 min)."""

import csv
import shutil

import pytest
from typer.testing import CliRunner

from genodist.cli import app

pytestmark = pytest.mark.workflow
cli = CliRunner()


def read_pairs(path, column):
    with open(path) as fh:
        return {(r["genome1"], r["genome2"]): float(r[column]) for r in csv.DictReader(fh, delimiter="\t")}


def run(args):
    r = cli.invoke(app, [*args, "-t", "4"])
    assert r.exit_code == 0, r.output


@pytest.mark.parametrize("method", ["anib", "skani"])
def test_ani(tmp_path, synth_genomes, method):
    if method == "skani" and shutil.which("skani") is None:
        pytest.skip("skani not installed")
    out = tmp_path / "ani"
    run(["ani", "-m", method, "-g", str(synth_genomes), "-o", str(out)])
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    assert len(ani) == 6
    assert 97.5 < ani[("synA", "synB")] < 99.5  # ~1.6% simulated divergence
    assert ani[("synA", "synC")] < 90
    assert (out / "ANI_matrix.tsv").read_text().startswith("genome\tsynA\tsynB\tsynC\n")
    assert (out / "ANI_heatmap.pdf").stat().st_size > 0


@pytest.mark.parametrize("flag", ["-g", "-p"])
def test_aai(tmp_path, synth_genomes, synth_proteins, flag):
    out = tmp_path / "aai"
    run(["aai", flag, str(synth_genomes if flag == "-g" else synth_proteins), "-o", str(out)])
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    assert len(aai) == 6
    assert aai[("synA", "synB")] > 97
    assert 70 < aai[("synA", "synC")] < 80
    assert (out / "AAI_heatmap.pdf").stat().st_size > 0


def test_rerun_is_noop_and_resumes(tmp_path, synth_proteins):
    out = tmp_path / "aai"
    run(["aai", "-p", str(synth_proteins), "-o", str(out)])
    first = (out / "AAI_results.tsv").read_text()
    # simulate an interruption: drop some intermediate results and rerun
    shutil.rmtree(out / "intermediate" / "aai" / "pairs")
    run(["aai", "-p", str(synth_proteins), "-o", str(out)])
    assert (out / "AAI_results.tsv").read_text() == first
