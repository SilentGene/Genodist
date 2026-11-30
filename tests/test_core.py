# SPDX-License-Identifier: AGPL-3.0-or-later
"""Unit tests for genodist.core."""

import math

import pytest

from genodist.core.aai import aai_from_blast_pair, calculate_aai, find_bbh, parse_blastp_output
from genodist.core.ani import (
    AniResult,
    parse_anib_blast,
    parse_skani_edges,
    read_ani_pair,
    write_ani_pair,
    write_ani_tables,
)
from genodist.core.fasta import fasta_length, fragment_genome, read_fasta, rename_fasta_headers


def test_fragment_genome_keeps_tails(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">c1 desc\n" + "A" * 1500 + "\n>c2\n" + "CCGG" * 250 + "\n")
    out = tmp_path / "frags.fna"
    # c1 -> 1020 + 480 ; c2 (1000 nt) -> 1000
    assert fragment_genome(fa, out, 1020) == 3
    recs = list(read_fasta(out))
    assert [h for h, _ in recs] == ["frag00001", "frag00002", "frag00003"]
    assert [len(s) for _, s in recs] == [1020, 480, 1000]
    assert fasta_length(fa) == fasta_length(out) == 2500


def test_rename_headers(tmp_path):
    fa = tmp_path / "p.faa"
    fa.write_text(">a desc\nMK\n>b\nMV\n")
    out = tmp_path / "r.faa"
    assert rename_fasta_headers(fa, out) == 2
    headers = [line for line in out.read_text().splitlines() if line.startswith(">")]
    assert headers[0].endswith("_1") and headers[1].endswith("_2")
    assert len(set(headers)) == 2


def anib_row(q, pident, length, mismatch, gaps, qlen=1020):
    # qseqid sseqid length mismatch pident nident qlen slen qstart qend sstart send positive ppos gaps
    return f"{q}\ts\t{length}\t{mismatch}\t{pident}\t0\t{qlen}\t5000\t1\t{length}\t1\t{length}\t0\t0\t{gaps}\n"


def test_parse_anib_blast_filters(tmp_path):
    tsv = tmp_path / "b.tsv"
    tsv.write_text(
        anib_row("f1", 99.0, 1000, 10, 0)  # kept: cov 0.98, id 0.97
        + anib_row("f1", 50.0, 1000, 500, 0)  # second hit of f1 ignored
        + anib_row("f2", 90.0, 800, 80, 50)  # cov (800-50)/1020=0.735, id 670/1020=0.66 -> kept
        + anib_row("f3", 95.0, 700, 35, 0)  # cov 700/1020 = 0.686 < 0.7 -> dropped
        + anib_row("f4", 40.0, 900, 600, 0)  # id 300/1020 = 0.29 < 0.3 -> dropped
        + anib_row("f4", 85.0, 900, 135, 0)  # next hit of f4 passes -> kept
        + anib_row("f5", 97.0, 400, 12, 0, qlen=480)  # short tail fragment: cov 0.83 -> kept
    )
    ani, af, n = parse_anib_blast(tsv, query_length=10_000)
    assert n == 4
    assert ani == pytest.approx((99.0 + 90.0 + 85.0 + 97.0) / 4)
    assert af == pytest.approx(100 * (1000 + 750 + 900 + 400) / 10_000)


def test_parse_anib_blast_no_hits(tmp_path):
    tsv = tmp_path / "empty.tsv"
    tsv.write_text("")
    ani, af, n = parse_anib_blast(tsv, 1000)
    assert math.isnan(ani) and af == 0 and n == 0


def test_parse_skani_edges(tmp_path):
    tsv = tmp_path / "skani.tsv"
    tsv.write_text(
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
        "/x/a.fna\t/x/b.fna\t97.5\t90.1\t80.2\tca\tcb\n"
    )
    res = {(r.query, r.reference): r for r in parse_skani_edges(tsv, {"/x/a.fna": "a", "/x/b.fna": "b"})}
    assert res[("b", "a")] == AniResult("b", "a", 97.5, 80.2)
    assert res[("a", "b")] == AniResult("a", "b", 97.5, 90.1)


def test_ani_tables_roundtrip(tmp_path):
    pair = tmp_path / "p.tsv"
    write_ani_pair(pair, AniResult("a", "b", 97.123456, 88.5))
    assert read_ani_pair(pair) == AniResult("a", "b", 97.1235, 88.5)
    results = [AniResult("a", "b", 97.0, 88.5), AniResult("b", "a", 96.0, 90.0)]
    table, matrix = tmp_path / "t.tsv", tmp_path / "m.tsv"
    write_ani_tables(results, ["a", "b", "c"], table, matrix)
    rows = table.read_text().splitlines()
    assert rows[0] == "genome1\tgenome2\tANI\tAF"
    assert len(rows) == 1 + 6
    assert "a\tc\tNA\tNA" in rows
    m = [line.split("\t") for line in matrix.read_text().splitlines()]
    assert m[0] == ["genome", "a", "b", "c"]
    assert m[1] == ["a", "100", "97.0000", "NA"]
    assert m[2][1] == "96.0000"


def write_blastp(path, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_aai_pipeline(tmp_path):
    ab, ba = tmp_path / "ab.tsv", tmp_path / "ba.tsv"
    # qseqid sseqid pident length qlen slen
    write_blastp(ab, [("a1", "b1", 90, 100, 100, 100), ("a2", "b2", 80, 100, 100, 100), ("a3", "b3", 25, 100, 100, 100)])
    write_blastp(ba, [("b1", "a1", 90, 100, 100, 100), ("b2", "a9", 80, 100, 100, 100)])
    hits = parse_blastp_output(ab)
    assert [h["query"] for h in hits] == ["a1", "a2"]  # a3 fails identity filter
    bbh = find_bbh(hits, parse_blastp_output(ba))
    assert [h["query"] for h in bbh] == ["a1"]
    r = aai_from_blast_pair(ab, ba)
    assert r["aai"] == pytest.approx(90.0)
    assert r["hit_count"] == 1


def test_calculate_aai_empty():
    assert calculate_aai([], 10)["aai"] == 0
