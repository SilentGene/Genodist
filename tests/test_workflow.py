# SPDX-License-Identifier: AGPL-3.0-or-later
"""End-to-end runs of the Snakemake workflow on the synthetic genomes (~1 min)."""

import csv
import shutil

import pytest
from typer.testing import CliRunner

from genodist.cli import app
from genodist.core.synteny import summary_outputs
from genodist.core.tree import output_files

pytestmark = pytest.mark.workflow
cli = CliRunner()


def read_pairs(path, column):
    with open(path) as fh:
        return {(r["genome1"], r["genome2"]): float(r[column]) for r in csv.DictReader(fh, delimiter="\t")}


def assert_report(out, metric):
    for f in output_files(metric) + summary_outputs(metric):
        assert (out / f).stat().st_size > 0, f
    tree = (out / f"{metric}_UPGMA.nwk").read_text()
    assert all(g in tree for g in ("synA", "synB", "synC"))
    # synA and synB are the closest pair in every measure
    assert "(synA:" in tree and ",synB:" in tree.split("(synA:")[1].split(")")[0]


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
    assert_report(out, "ANI")
    if method == "anib":  # skani mode needs minimap2 for the plots
        assert (out / "ANI_clusters.tsv").read_text().count("\t1\t2\n") == 2  # synA + synB: one species
    plots = out / "plots" / "ANI"
    # 3 genomes: every pair, every genome's identity profile, and the linear plot
    assert sorted(p.name for p in (plots / "dotplot").glob("*.png")) == [
        "synB_vs_synA.png", "synC_vs_synA.png", "synC_vs_synB.png"]  # fmt: skip
    assert len(list((plots / "profile").glob("*.pdf"))) == 3 and (plots / "linear.png").stat().st_size > 0


def test_ani_reference_plots(tmp_path, synth_genomes):
    out = tmp_path / "ani"
    run(["ani", "-g", str(synth_genomes), "-o", str(out), "--reference", "synB"])
    plots = out / "plots" / "ANI"
    assert sorted(p.name for p in (plots / "dotplot").glob("*.pdf")) == ["synA_vs_synB.pdf", "synC_vs_synB.pdf"]
    assert [p.name for p in (plots / "profile").glob("*.pdf")] == ["synB.pdf"]


@pytest.mark.parametrize(("flag", "program"), [("-g", "blast"), ("-p", "blast"), ("-p", "diamond")])
def test_aai(tmp_path, synth_genomes, synth_proteins, flag, program):
    if program == "diamond" and shutil.which("diamond") is None:
        pytest.skip("diamond not installed")
    out = tmp_path / "aai"
    run(["aai", flag, str(synth_genomes if flag == "-g" else synth_proteins), "-o", str(out), "--program", program])
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    orthologs = read_pairs(out / "AAI_results.tsv", "orthologs")
    assert len(aai) == 6
    assert aai[("synA", "synB")] == aai[("synB", "synA")] > 97
    assert 70 < aai[("synA", "synC")] < 80
    # synC keeps 38 of synA's 45 genes (see tests/data/make_synthetic.py); with -g the genes come
    # from Prodigal, which mispredicts a couple of the heavily mutated synthetic ORFs
    assert orthologs[("synA", "synB")] == 45
    assert orthologs[("synA", "synC")] == 38 if flag == "-p" else 34 <= orthologs[("synA", "synC")] <= 38
    assert_report(out, "AAI")
    # gene-order plots need gene coordinates: Prodigal (-g), not the synthetic protein headers (-p)
    plots = out / "plots" / "AAI"
    if flag == "-g":
        assert len(list((plots / "dotplot").glob("*.png"))) == 3 and (plots / "linear.pdf").exists()
        assert not (plots / "profile").exists()
    else:
        assert not plots.exists()


def test_rerun_is_noop_and_resumes(tmp_path, synth_proteins):
    out = tmp_path / "aai"
    run(["aai", "-p", str(synth_proteins), "-o", str(out)])
    first = (out / "AAI_results.tsv").read_text()
    # simulate an interruption: drop some intermediate results and rerun
    shutil.rmtree(out / "intermediate" / "aai" / "blast" / "pairs")
    run(["aai", "-p", str(synth_proteins), "-o", str(out)])
    assert (out / "AAI_results.tsv").read_text() == first


def test_pocp_reuses_aai_searches(tmp_path, synth_proteins):
    out = tmp_path / "shared"
    run(["aai", "-p", str(synth_proteins), "-o", str(out)])
    hits = sorted((out / "intermediate" / "search" / "blast" / "hits").glob("*.tsv"))
    assert len(hits) == 6
    mtimes = [h.stat().st_mtime_ns for h in hits]
    run(["pocp", "-p", str(synth_proteins), "-o", str(out)])
    assert [h.stat().st_mtime_ns for h in hits] == mtimes  # searches were not rerun
    pocp = read_pairs(out / "POCP_results.tsv", "POCP")
    assert pocp[("synA", "synB")] == 100
    # 38 shared genes conserved in both directions: (38 + 38) / (45 + 44)
    assert pocp[("synA", "synC")] == pytest.approx(100 * 76 / 89, abs=1e-3)
    assert_report(out, "POCP")


def test_pocp_from_genomes_diamond(tmp_path, synth_genomes):
    out = tmp_path / "pocp"
    run(["pocp", "-g", str(synth_genomes), "-o", str(out), "--program", "diamond"])
    pocp = read_pairs(out / "POCP_results.tsv", "POCP")
    assert pocp[("synA", "synB")] > 99 and 75 < pocp[("synA", "synC")] < 90

