# SPDX-License-Identifier: AGPL-3.0-or-later
"""Unit tests for genodist.core."""

import math

import pytest

from genodist.core.aai import (
    AaiResult,
    aai_pair,
    best_hits,
    read_aai_pair,
    write_aai_pair,
    write_aai_tables,
)
from genodist.core.ani import (
    AniResult,
    parse_anib_blast,
    parse_skani_edges,
    read_ani_pair,
    write_ani_pair,
    write_ani_tables,
)
from genodist.core.fasta import count_sequences, fasta_length, fragment_genome, prepare_proteins, read_fasta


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


def test_prepare_proteins(tmp_path):
    fa = tmp_path / "p.faa"
    fa.write_text(">a long header|x\nMKV*\n>b\nMV\nLL\n>empty\n*\n")
    out = tmp_path / "r.faa"
    assert prepare_proteins(fa, out) == 2
    assert out.read_text() == ">p1\nMKV\n>p2\nMVLL\n"
    assert count_sequences(out) == 2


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
    assert rows[0] == "genome1\tgenome2\tANI\tAF\tAF1\tAF2"
    assert len(rows) == 1 + 6
    assert "a\tb\t97.0000\t88.50\t88.50\t90.00" in rows  # AF2 from the b -> a direction
    assert "a\tc\tNA\tNA\tNA\tNA" in rows
    m = [line.split("\t") for line in matrix.read_text().splitlines()]
    assert m[0] == ["genome", "a", "b", "c"]
    assert m[1] == ["a", "100", "97.0000", "NA"]
    assert m[2][1] == "96.0000"


def search_row(q, s, pident, qstart, qend, qlen, bitscore, evalue=1e-50):
    # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
    return f"{q}\t{s}\t{pident}\t{qend - qstart + 1}\t0\t0\t{qstart}\t{qend}\t1\t100\t{evalue}\t{bitscore}\t{qlen}\t100\n"


def test_best_hits_filters_and_ties(tmp_path):
    tsv = tmp_path / "ab.tsv"
    tsv.write_text(
        search_row("a1", "b1", 90, 1, 100, 100, 200)
        + search_row("a1", "b2", 95, 1, 100, 100, 250)  # higher bitscore wins
        + search_row("a2", "b3", 80, 1, 100, 100, 150)
        + search_row("a2", "b4", 81, 1, 100, 100, 150)  # tie kept
        + search_row("a3", "b5", 29.9, 1, 100, 100, 300)  # identity < 30
        + search_row("a4", "b6", 90, 1, 69, 100, 300)  # coverage 69% < 70
        + search_row("a5", "b7", 90, 1, 100, 100, 300, evalue=1e-3)  # e-value too high
    )
    best = best_hits(tsv)
    assert sorted(best) == ["a1", "a2"]
    assert [h.subject for h in best["a1"]] == ["b2"]
    assert [h.subject for h in best["a2"]] == ["b3", "b4"]
    assert "a5" in best_hits(tsv, max_evalue=1e-2)


def test_aai_pair(tmp_path):
    ab, ba = tmp_path / "ab.tsv", tmp_path / "ba.tsv"
    ab.write_text(
        search_row("a1", "b1", 90, 1, 100, 100, 200)
        + search_row("a2", "b2", 80, 1, 100, 100, 200)
        + search_row("a3", "b3", 70, 1, 100, 100, 200)
    )
    ba.write_text(
        search_row("b1", "a1", 92, 1, 100, 100, 200)  # RBH, mean identity 91
        + search_row("b2", "a2", 78, 1, 100, 100, 200)  # RBH, mean identity 79
        + search_row("b3", "a9", 70, 1, 100, 100, 200)  # not reciprocal
    )
    r = aai_pair("A", "B", ab, ba, proteins1=10, proteins2=4)
    assert r.orthologs == 2
    assert r.aai == pytest.approx(85.0)
    assert r.sd == pytest.approx(6.0)  # population SD of [91, 79]
    assert r.of == pytest.approx(50.0)  # 2 / min(10, 4)
    assert (r.of1, r.of2) == pytest.approx((20.0, 50.0))  # 2 / 10, 2 / 4
    assert (r.swapped().of1, r.swapped().of2) == pytest.approx((50.0, 20.0))
    assert r.swapped() == AaiResult("B", "A", r.aai, r.sd, 2, 4, 10, 50.0)


def test_aai_no_orthologs(tmp_path):
    empty = tmp_path / "e.tsv"
    empty.write_text("")
    r = aai_pair("A", "B", empty, empty, 5, 5)
    assert math.isnan(r.aai) and r.orthologs == 0 and r.of == 0


def test_aai_tables(tmp_path):
    pair = tmp_path / "p.tsv"
    r = AaiResult("a", "b", 85.0, 6.0, 2, 10, 4, 50.0)
    write_aai_pair(pair, r)
    assert read_aai_pair(pair) == r
    table, matrix = tmp_path / "t.tsv", tmp_path / "m.tsv"
    write_aai_tables([r], ["a", "b"], table, matrix)
    rows = table.read_text().splitlines()
    assert rows[0] == "genome1\tgenome2\tAAI\tSD\torthologs\tproteins1\tproteins2\tOF\tOF1\tOF2"
    assert rows[2] == "b\ta\t85.0000\t6.0000\t2\t4\t10\t50.00\t50.00\t20.00"
    assert matrix.read_text().splitlines()[1:] == ["a\t100\t85.0000", "b\t85.0000\t100"]
