# SPDX-License-Identifier: AGPL-3.0-or-later
"""The web tool's Python layer (web_tool/py/webapi.py), run with CPython."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

from genodist.core.aai import aai_pair
from genodist.core.pocp import pocp_pair

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("webapi", ROOT / "web_tool" / "py" / "webapi.py")
webapi = importlib.util.module_from_spec(spec)
sys.modules["webapi"] = webapi
spec.loader.exec_module(webapi)


def row(q, s, pident, qstart, qend, qlen, bitscore=100):
    return f"{q}\t{s}\t{pident}\t{qend - qstart + 1}\t0\t0\t{qstart}\t{qend}\t1\t100\t1e-30\t{bitscore}\t{qlen}\t100\n"


def test_settings_match_cli():
    s = json.loads(webapi.settings())
    assert s["fragment_length"] == 1020
    assert "-xdrop_gap_final" in s["anib_blastn_args"] and s["anib_outfmt"].startswith("6 qseqid")


def test_inspect_and_fragments(synth_genomes, synth_proteins):
    g = (synth_genomes / "synA.fna").read_text()
    assert json.loads(webapi.inspect_fasta(g))["type"] == "dna"
    assert json.loads(webapi.inspect_fasta((synth_proteins / "synA.faa").read_text()))["type"] == "protein"
    f = json.loads(webapi.fragments(g))
    assert f["n"] == f["fasta"].count(">") and f["length"] > 30000


def test_clean_proteins():
    assert webapi.clean_proteins(">x desc\nMKV*\n>y\nMA\n") == ">p1\nMKV\n>p2\nMA\n"
    with pytest.raises(ValueError):
        webapi.clean_proteins(">x\n*\n")


def test_protein_pair_equals_core(tmp_path):
    h12 = row("a1", "b1", 90, 1, 100, 100) + row("a2", "b2", 80, 1, 100, 100)
    h21 = row("b1", "a1", 92, 1, 100, 100) + row("b2", "a2", 78, 1, 100, 100)
    (tmp_path / "h12").write_text(h12)
    (tmp_path / "h21").write_text(h21)
    aai_opts = {"min_identity": 30, "min_coverage": 70, "max_evalue": 1e-5}
    pocp_opts = {"min_identity": 40, "min_coverage": 50, "max_evalue": 1e-5}
    r = json.loads(webapi.protein_pair("A", "B", h12, h21, 10, 4, json.dumps(aai_opts), json.dumps(pocp_opts)))
    core_aai = aai_pair("A", "B", tmp_path / "h12", tmp_path / "h21", 10, 4)
    core_pocp = pocp_pair("A", "B", tmp_path / "h12", tmp_path / "h21", 10, 4)
    assert r["aai"]["aai"] == pytest.approx(core_aai.aai) and r["aai"]["orthologs"] == core_aai.orthologs
    assert r["pocp"]["pocp"] == pytest.approx(core_pocp.pocp)


def test_report_files_and_order():
    pairs = [
        {"query": a, "reference": b, "ani": v, "af": 90.0}
        for (a, b), v in {("x", "y"): 99.0, ("y", "x"): 98.0, ("x", "z"): 80.0, ("z", "x"): 81.0,
                          ("y", "z"): None, ("z", "y"): 79.0}.items()  # fmt: skip
    ]
    rep = json.loads(webapi.report("ANI", json.dumps(["x", "y", "z"]), json.dumps(pairs)))
    assert set(rep["files"]) == {f"ANI_{s}" for s in ("results.tsv", "matrix.tsv", "distance.tsv", "UPGMA.nwk", "NJ.nwk")}
    assert rep["files"]["ANI_results.tsv"].splitlines()[0] == "genome1\tgenome2\tANI\tAF"
    assert "y\tz\tNA\t90.00" in rep["files"]["ANI_results.tsv"]  # ANI missing, AF given
    assert rep["values"][1][2] is None and rep["missing"] == 0  # filled from the z->y direction
    assert sorted(rep["order"]) == [0, 1, 2] and abs(rep["order"].index(0) - rep["order"].index(1)) == 1  # x,y adjacent


def test_predict_proteins(synth_genomes):
    pytest.importorskip("pyrodigal")
    faa = webapi.predict_proteins((synth_genomes / "synA.fna").read_text())
    assert faa.startswith(">p1\n") and faa.count(">") >= 40
