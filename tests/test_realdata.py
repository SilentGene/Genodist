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
        return {(r["genome1"], r["genome2"]): float(r[column]) for r in csv.DictReader(fh, delimiter="\t")}


def test_ani_subset(tmp_path):
    out = tmp_path / "ani"
    r = cli.invoke(app, ["ani", "-g", str(subset_dir(tmp_path, "genomes", "fna")), "-o", str(out)])
    assert r.exit_code == 0, r.output
    ani = read_pairs(out / "ANI_results.tsv", "ANI")
    assert ani[("Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13")] > 98
    assert ani[("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")] < 95


def test_aai_subset(tmp_path):
    out = tmp_path / "aai"
    r = cli.invoke(app, ["aai", "-p", str(subset_dir(tmp_path, "proteins", "faa")), "-o", str(out)])
    assert r.exit_code == 0, r.output
    aai = read_pairs(out / "AAI_results.tsv", "AAI")
    same_species = aai[("Ctrachomatis_D_UW3", "Ctrachomatis_A_HAR13")]
    other_species = aai[("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")]
    assert same_species > 98
    assert other_species < same_species
