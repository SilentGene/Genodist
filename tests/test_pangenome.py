# SPDX-License-Identifier: AGPL-3.0-or-later
import csv
import math
import shutil

import pytest
from typer.testing import CliRunner

from genodist.cli import app
from genodist.core.pangenome import gene_content_similarity, nucleotide_identity, read_rtab

cli = CliRunner()


def test_read_rtab_and_jaccard(tmp_path):
    rtab = tmp_path / "g.Rtab"
    rtab.write_text("Gene\tA\tB\tC\ng1\t1\t1\t1\ng2\t1\t0\t1\ng3\t0\t1\t0\ng4\t2\t0\t0\n")
    genomes, present = read_rtab(rtab)
    assert genomes == ["A", "B", "C"]
    assert present == {"A": {"g1", "g2", "g4"}, "B": {"g1", "g3"}, "C": {"g1", "g2"}}
    sims = {(a, b): (j, s, n1, n2) for a, b, j, s, n1, n2 in gene_content_similarity(present)}
    assert sims[("A", "B")] == (pytest.approx(25.0), 1, 3, 2)  # {g1} / {g1,g2,g3,g4}
    assert sims[("A", "C")][0] == pytest.approx(100 * 2 / 3)
    assert math.isnan(gene_content_similarity({"x": set(), "y": set()})[0][2])


def test_nucleotide_identity():
    assert nucleotide_identity("ACGT-A", "ACGTTC") == (80.0, 5)  # gap column skipped
    assert nucleotide_identity("ACNT", "ACGT") == (100.0, 3)  # ambiguous base skipped


@pytest.mark.workflow
def test_orthofinder_workflow(tmp_path, synth_genomes):
    if shutil.which("orthofinder") is None:
        pytest.skip("orthofinder not installed")
    out = tmp_path / "pan"
    r = cli.invoke(app, ["pangenome", "-g", str(synth_genomes), "-o", str(out), "--tree", "fasttree", "-t", "4"])
    assert r.exit_code == 0, r.output
    summary = (out / "Pangenome_summary.txt").read_text()
    # synC keeps 38 of synA's 45 genes (tests/data/make_synthetic.py)
    assert "Core families (present in all genomes)\t38" in summary
    with open(out / "GeneContent_results.tsv") as fh:
        rows = {(x["genome1"], x["genome2"]): x for x in csv.DictReader(fh, delimiter="\t")}
    assert float(rows[("synA", "synB")]["jaccard"]) == 100
    assert int(rows[("synA", "synC")]["shared_families"]) == 38
    with open(out / "CoreGenome_results.tsv") as fh:
        core = {(x["genome1"], x["genome2"]): float(x["identity"]) for x in csv.DictReader(fh, delimiter="\t")}
    assert core[("synA", "synB")] > 97 > 80 > core[("synA", "synC")] > 70
    for f in ("SpeciesTree_STAG.nwk", "CoreGenome_alignment.aln", "CoreGenome_fasttree.nwk",
              "GeneContent_heatmap.png", "CoreGenome_UPGMA.nwk", "Pangenome_presence_absence.Rtab"):  # fmt: skip
        assert (out / f).stat().st_size > 0, f


@pytest.mark.workflow
def test_panaroo_rejects_divergent_genomes(tmp_path, synth_genomes):
    if shutil.which("panaroo") is None:
        pytest.skip("panaroo not installed")
    out = tmp_path / "pan"
    r = cli.invoke(app, ["pangenome", "-m", "panaroo", "-g", str(synth_genomes), "-o", str(out), "-t", "4"])
    assert r.exit_code != 0  # synC is ~75% identical to synA: too divergent for Panaroo


def test_panaroo_needs_genomes(tmp_path, synth_proteins):
    r = cli.invoke(app, ["pangenome", "-m", "panaroo", "-p", str(synth_proteins), "-o", str(tmp_path / "o")])
    assert r.exit_code == 2 and "Panaroo needs genome sequences" in r.output


def test_pangenome_needs_three_genomes(tmp_path, synth_genomes):
    d = tmp_path / "two"
    d.mkdir()
    for n in ("synA", "synB"):
        shutil.copy(synth_genomes / f"{n}.fna", d)
    r = cli.invoke(app, ["pangenome", "-g", str(d), "-o", str(tmp_path / "o")])
    assert r.exit_code == 2 and "at least 3" in r.output
