# SPDX-License-Identifier: AGPL-3.0-or-later
"""Regression tests on the 6 NCBI test genomes against reference implementations.

Run with:  pixi run fetch-testdata && GENODIST_REALDATA=1 pixi run pytest -m realdata
Expected values in tests/data/expected/ were produced with pyani (ANIb) and CompareM (AAI).
"""

import csv
import math
import os

import pytest
from typer.testing import CliRunner

from genodist.cli import app

from .conftest import DATA

pytestmark = pytest.mark.realdata
cli = CliRunner()
SAME_SPECIES = ("Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13")
SAME_GENUS = ("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")
N_PAIRS = 30  # 6 genomes, ordered pairs


def read_pairs(path, column):
    with open(path) as fh:
        return {
            (r["genome1"], r["genome2"]): float(r[column].replace("NA", "nan"))
            for r in csv.DictReader(fh, delimiter="\t")
        }


def read_pyani(path):
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#")]
    cols = rows[0][1:]
    return {(r[0], c): 100 * float(v) for r in rows[1:] for c, v in zip(cols, r[1:]) if r[0] != c}


def read_comparem(path):
    """Both orientations of each CompareM pair -> (AAI, orthologs)."""
    out = {}
    with open(path) as fh:
        for r in csv.reader(fh, delimiter="\t"):
            if r[0].startswith("#"):
                continue
            a, _, b, _, n, aai, _, _ = r
            out[(a, b)] = out[(b, a)] = (float(aai), int(n))
    return out


def run(args):
    r = cli.invoke(app, args)
    assert r.exit_code == 0, r.output


def test_anib_matches_pyani(tmp_path):
    out = tmp_path / "ani"
    run(["ani", "-m", "anib", "-g", str(DATA / "genomes"), "-o", str(out)])
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    af = read_pairs(out / "ANI_results.tsv", "AF")
    exp_ani = read_pyani(DATA / "expected" / "pyani_ANIb_percentage_identity.tab")
    exp_af = read_pyani(DATA / "expected" / "pyani_ANIb_alignment_coverage.tab")
    assert len(ani) == len(exp_ani) == N_PAIRS
    for pair, value in exp_ani.items():
        assert ani[pair] == pytest.approx(value, abs=0.01), pair
        assert af[pair] == pytest.approx(exp_af[pair], abs=0.05), pair


def test_skani(tmp_path):
    out = tmp_path / "ani"
    run(["ani", "-m", "skani", "-g", str(DATA / "genomes"), "-o", str(out)])
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    assert len(ani) == N_PAIRS
    assert ani[SAME_SPECIES] > 99
    assert math.isnan(ani[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")])  # below skani's ~80% screen


def test_aai_matches_comparem(tmp_path):
    """DIAMOND default mode + e-value 1e-3 reproduces CompareM's settings."""
    out = tmp_path / "aai"
    run(
        ["aai", "-p", str(DATA / "proteins"), "-o", str(out),
         "--program", "diamond", "--sensitivity", "default", "--evalue", "1e-3"]
    )  # fmt: skip
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    orthologs = read_pairs(out / "AAI_results.tsv", "orthologs")
    expected = read_comparem(DATA / "expected" / "comparem_aai_summary.tsv")
    assert len(aai) == len(expected) == N_PAIRS
    for pair, (exp_aai, exp_n) in expected.items():
        assert aai[pair] == pytest.approx(exp_aai, abs=0.2), pair
        assert orthologs[pair] == pytest.approx(exp_n, abs=5), pair


def test_aai_blast(tmp_path):
    out = tmp_path / "aai"
    run(["aai", "-p", str(DATA / "proteins"), "-o", str(out), "--program", "blast"])
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    expected = read_comparem(DATA / "expected" / "comparem_aai_summary.tsv")
    assert aai[SAME_SPECIES] > 99
    # BLASTP is more sensitive than DIAMOND's default mode: slightly lower AAI for distant pairs
    for pair, (exp_aai, _) in expected.items():
        assert aai[pair] == pytest.approx(exp_aai, abs=2.0), pair
    assert aai[SAME_GENUS] > aai[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")]


def read_pocp_reference(path):
    out = {}
    with open(path) as fh:
        rows = [line for line in fh if not line.startswith("#")]
    for r in csv.DictReader(rows, delimiter="\t"):
        out[(r["genome1"], r["genome2"])] = out[(r["genome2"], r["genome1"])] = float(r["POCP"])
    return out


@pytest.mark.parametrize(("program", "tolerance"), [("blast", 0.01), ("diamond", 1.0)])
def test_pocp_matches_reference(tmp_path, program, tolerance):
    out = tmp_path / "pocp"
    run(["pocp", "-p", str(DATA / "proteins"), "-o", str(out), "--program", program])
    pocp = read_pairs(out / "POCP_results.tsv", "POCP")
    expected = read_pocp_reference(DATA / "expected" / "pocp_blastp_reference.tsv")
    assert len(pocp) == len(expected) == N_PAIRS
    for pair, value in expected.items():
        assert pocp[pair] == pytest.approx(value, abs=tolerance), pair
    # genus boundary (~50%): Chlamydia species above, Waddlia (other family) below
    assert pocp[SAME_GENUS] > 50 > pocp[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")]


def test_16s(tmp_path):
    out = tmp_path / "16s"
    run(["16s", "-g", str(DATA / "genomes"), "-o", str(out), "--tree", "fasttree"])
    with open(out / "16S_summary.tsv") as fh:
        copies = {r["genome"]: int(r["16S_copies"]) for r in csv.DictReader(fh, delimiter="\t")}
    # rRNA operon counts: C. trachomatis/C. muridarum 2, C. psittaci/C. abortus 1
    assert copies["Ctrachomatis_D_UW3"] == copies["Cmuridarum_Nigg"] == 2
    assert copies["Cpsittaci_6BC"] == copies["Cabortus_NL2354"] == 1
    ident = read_pairs(out / "16S_results.tsv", "identity")
    assert ident[SAME_SPECIES] > 99.5
    assert ident[("Cpsittaci_6BC", "Cabortus_NL2354")] > 99.5
    assert 98 < ident[SAME_GENUS] < 99
    assert ident[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")] < 90


@pytest.mark.parametrize(("marker_set", "metric", "tree"), [("bac120", "bac120", "iqtree"), ("ubcg", "UBCG", "fasttree"), ("cog27", "COG27", "fasttree"), ("cog25", "COG25", "fasttree")])
def test_markers(tmp_path, marker_set, metric, tree):
    db = os.environ.get("GENODIST_MARKER_DB")
    if not db:
        pytest.skip("set GENODIST_MARKER_DB to a database from `genodist download markers`")
    out = tmp_path / marker_set
    run(["markers", "-s", marker_set, "--db", db, "-p", str(DATA / "proteins"), "-o", str(out), "--tree", tree])
    with open(out / f"{metric}_summary.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 6 and all(r["status"] == "used" for r in rows)
    assert all(float(r["completeness"]) > 80 for r in rows)
    ident = read_pairs(out / f"{metric}_results.tsv", "identity")
    assert ident[SAME_SPECIES] > 99
    assert ident[SAME_SPECIES] > ident[SAME_GENUS] > ident[("Ctrachomatis_D_UW3", "Cpsittaci_6BC")]
    assert ident[("Ctrachomatis_D_UW3", "Cpsittaci_6BC")] > ident[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")]
    tree_text = (out / f"{metric}_{tree}.nwk").read_text()
    assert all(r["genome"] in tree_text for r in rows)


def test_pangenome_orthofinder(tmp_path):
    out = tmp_path / "pan"
    run(["pangenome", "-p", str(DATA / "proteins"), "-o", str(out), "--tree", "fasttree"])
    jac = read_pairs(out / "GeneContent_results.tsv", "jaccard")
    # from RefSeq proteins, strain-level annotation differences keep same-species values ~95, not ~100
    assert jac[SAME_SPECIES] > jac[SAME_GENUS] > 80 > 50 > jac[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")]
    tree = (out / "SpeciesTree_STAG.nwk").read_text()
    assert "Ctrachomatis_D_UW3" in tree and "Wchondrophila_WSU86" in tree
    summary = (out / "Pangenome_summary.txt").read_text()
    n_sco = int(next(line.split("\t")[1] for line in summary.splitlines() if line.startswith("Single-copy core")))
    assert n_sco > 400


def test_pangenome_panaroo_within_species(tmp_path):
    ctr = DATA / "ctrachomatis" / "genomes"
    if not ctr.is_dir():
        pytest.skip("run `pixi run fetch-testdata` to get the C. trachomatis strains")
    out = tmp_path / "pan"
    run(["pangenome", "-m", "panaroo", "-g", str(ctr), "-o", str(out), "--tree", "fasttree"])
    summary = (out / "Pangenome_summary.txt").read_text()
    n_core = int(next(line.split("\t")[-1] for line in summary.splitlines() if line.startswith("Core genes")))
    assert n_core > 800
    jac = read_pairs(out / "GeneContent_results.tsv", "jaccard")
    assert min(v for v in jac.values()) > 97
    # serovar groups: ocular A + C, urogenital D + J
    tree = (out / "CoreGenome_fasttree.nwk").read_text()
    assert all(n in tree for n in ("Ctr_A_HAR13", "Ctr_C_TW3", "Ctr_D_UW3", "Ctr_J_UW36", "Ctr_L2_434"))
    core = read_pairs(out / "CoreGenome_results.tsv", "identity")
    assert core[("Ctr_A_HAR13", "Ctr_C_TW3")] > core[("Ctr_A_HAR13", "Ctr_L2_434")]


def test_pangenome_panaroo_rejects_divergent(tmp_path):
    r = cli.invoke(app, ["pangenome", "-m", "panaroo", "-g", str(DATA / "genomes"), "-o", str(tmp_path / "pan")])
    assert r.exit_code != 0

