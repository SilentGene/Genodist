# SPDX-License-Identifier: AGPL-3.0-or-later
"""Smoke tests on a subset of the NCBI test genomes.

Run with:  pixi run fetch-testdata && GENODIST_REALDATA=1 pixi run pytest -m realdata
"""

import csv
import os

import pytest
from typer.testing import CliRunner

from genodist.cli import app

from .conftest import DATA

pytestmark = pytest.mark.realdata
cli = CliRunner()
# two strains of C. trachomatis + C. muridarum (same genus, different species)
SUBSET = ["Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13", "Cmuridarum_Nigg"]


def subset_dir(tmp_path, kind, ext):
    d = tmp_path / kind
    d.mkdir()
    for name in SUBSET:
        os.symlink(DATA / kind / f"{name}.{ext}", d / f"{name}.{ext}")
    return d


def read_pairs(path, column):
    with open(path) as fh:
        return {(r["genome1"], r["genome2"]): float(r[column].replace("NA", "nan")) for r in csv.DictReader(fh, delimiter="\t")}


@pytest.mark.parametrize("method", ["anib", "skani"])
def test_ani_subset(tmp_path, method):
    out = tmp_path / "ani"
    r = cli.invoke(app, ["ani", "-m", method, "-g", str(subset_dir(tmp_path, "genomes", "fna")), "-o", str(out)])
    assert r.exit_code == 0, r.output
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    assert ani[("Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13")] > 98
    # skani reports NA (nan) below ~80% ANI; "nan < 95" would be False, so check explicitly
    other = ani[("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")]
    assert other != other or other < 95


def test_aai_subset(tmp_path):
    out = tmp_path / "aai"
    r = cli.invoke(app, ["aai", "-p", str(subset_dir(tmp_path, "proteins", "faa")), "-o", str(out)])
    assert r.exit_code == 0, r.output
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    same_species = aai[("Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13")]
    other_species = aai[("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")]
    assert same_species > 98
    assert other_species < same_species


def read_pyani(path):
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if not line.startswith("#")]
    cols = rows[0][1:]
    return {(r[0], c): 100 * float(v) for r in rows[1:] for c, v in zip(cols, r[1:]) if r[0] != c}


def test_anib_matches_pyani(tmp_path):
    """All 15 genomes (~2-3 min on 8 cores): ANIb must reproduce pyani ANIb."""
    out = tmp_path / "ani"
    r = cli.invoke(app, ["ani", "-m", "anib", "-g", str(DATA / "genomes"), "-o", str(out)])
    assert r.exit_code == 0, r.output
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    af = read_pairs(out / "ANI_results.tsv", "AF")
    exp_ani = read_pyani(DATA / "expected" / "pyani_ANIb_percentage_identity.tab")
    exp_af = read_pyani(DATA / "expected" / "pyani_ANIb_alignment_coverage.tab")
    assert len(ani) == len(exp_ani) == 210
    for pair, value in exp_ani.items():
        assert ani[pair] == pytest.approx(value, abs=0.01), pair
        assert af[pair] == pytest.approx(exp_af[pair], abs=0.05), pair
