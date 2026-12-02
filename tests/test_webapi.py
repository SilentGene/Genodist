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
    r = json.loads(webapi.clean_proteins("X", ">x desc\nMKV*\n>y\nMA\n"))
    assert r == {"faa": ">p1\nMKV\n>p2\nMA\n", "coordinates": False}
    r = json.loads(webapi.clean_proteins("X", ">c_1 # 1 # 12 # 1 # ID=1\nMKV*\n>c_2 # 30 # 41 # -1 # ID=2\nMA\n"))
    assert r["coordinates"] and webapi.STORE["genes"]["X"]["p2"].strand == -1
    with pytest.raises(ValueError):
        webapi.clean_proteins("X", ">x\n*\n")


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
    assert set(rep["files"]) == {f"ANI_{s}" for s in ("results.tsv", "matrix.tsv", "distance.tsv", "UPGMA.nwk", "NJ.nwk", "clusters.tsv")}
    assert rep["files"]["ANI_results.tsv"].splitlines()[0] == "genome1\tgenome2\tANI\tAF\tAF1\tAF2"
    assert "y\tz\tNA\t90.00\t90.00\t90.00" in rep["files"]["ANI_results.tsv"]  # ANI missing, AF given
    assert rep["coverage"][0][1] == [90.0, 90.0] and rep["coverage"][0][0] is None
    assert rep["coverage_label"] == "aligned"
    assert rep["values"][1][2] is None and rep["missing"] == 0  # filled from the z->y direction
    assert sorted(rep["order"]) == [0, 1, 2] and abs(rep["order"].index(0) - rep["order"].index(1)) == 1  # x,y adjacent


def test_predict_proteins(synth_genomes):
    pytest.importorskip("pyrodigal")
    r = json.loads(webapi.predict_proteins("synA", (synth_genomes / "synA.fna").read_text()))
    assert r["faa"].startswith(">p1\n") and r["faa"].count(">") >= 40 and r["coordinates"]
    first = webapi.STORE["genes"]["synA"]["p1"]
    assert first.contig == "synA_contig1" and first.start < first.end


def anib_row(frag, sseqid, qs, qe, ss, se, pident=95.0):
    length = qe - qs + 1
    return "\t".join(map(str, [frag, sseqid, length, 0, pident, length, 1020, 5000, qs, qe, ss, se, 0, 0, 0])) + "\n"


def test_comparison_plots():
    webapi.reset()
    for name in ("A", "B"):
        webapi.register_genome(name, f">{name.lower()}1\n" + "ACGT" * 1250 + "\n")
    # B fragments 1-2 forward on A, fragment 3 inverted; A fragment 1 on B
    blast_ba = anib_row("frag00001", "a1", 1, 1020, 1, 1020) + anib_row("frag00002", "a1", 1, 1020, 1021, 2040) \
        + anib_row("frag00003", "a1", 1, 1020, 4000, 2981, 90.0)
    webapi.ani_pair("B", "A", blast_ba, 5000)
    webapi.ani_pair("A", "B", anib_row("frag00001", "b1", 1, 1020, 1, 1020), 5000)
    pairs = [{"query": "A", "reference": "B", "ani": 95.0, "af": 20.0}, {"query": "B", "reference": "A", "ani": 93.0, "af": 60.0}]
    rep = json.loads(webapi.report("ANI", json.dumps(["A", "B"]), json.dumps(pairs)))
    assert "ANI_clusters.tsv" in rep["files"] and len(rep["scatter"]["points"]) == 2
    assert json.loads(webapi.synteny_available("ANI")) == ["A", "B"]
    dp = json.loads(webapi.dotplot("ANI", "B", "A", "ANI"))
    assert len(dp["segments"]) == 3 and [s[4] for s in dp["segments"]] == ["+", "+", "-"]
    assert dp["coverage"] == "aligned: 60.0% of B, 20.0% of A"
    assert len(json.loads(webapi.dotplot("ANI", "A", "B", "ANI"))["segments"]) == 1
    prof = json.loads(webapi.profile("A"))
    assert prof["tracks"][0]["name"] == "B" and prof["tracks"][0]["aligned"] == pytest.approx(100.0 * 3060 / 5000)
    lin = json.loads(webapi.linear("ANI", "ANI"))
    assert [g["name"] for g in lin["genomes"]] == ["A", "B"] and len(lin["links"][0]["blocks"]) >= 1
