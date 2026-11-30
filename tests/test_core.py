# SPDX-License-Identifier: AGPL-3.0-or-later
"""Unit tests for genodist.core (current, pre-phase-2/3 algorithms)."""

import pytest

from genodist.core.aai import aai_from_blast_pair, calculate_aai, find_bbh, parse_blastp_output
from genodist.core.ani import cal_ani
from genodist.core.fasta import rename_fasta_headers, split_genome


def test_split_genome(tmp_path):
    fa = tmp_path / "g.fna"
    fa.write_text(">c1\n" + "A" * 1500 + "\n>c2\n" + "C" * 999 + "\n")
    out = tmp_path / "chunks.fna"
    # c1: windows starting at 0, 200, 400 (each 1000 bp); c2 (999 bp) yields none
    assert split_genome(fa, out, chop_len=1000, min_len=700, step=200) == 3
    lines = out.read_text().splitlines()
    assert len(lines) == 6 and all(len(s) == 1000 for s in lines[1::2])


def test_rename_headers(tmp_path):
    fa = tmp_path / "p.faa"
    fa.write_text(">a desc\nMK\n>b\nMV\n")
    out = tmp_path / "r.faa"
    assert rename_fasta_headers(fa, out) == 2
    headers = [line for line in out.read_text().splitlines() if line.startswith(">")]
    assert headers[0].endswith("_1") and headers[1].endswith("_2")
    assert len(set(headers)) == 2


def test_cal_ani(tmp_path):
    tsv = tmp_path / "b.tsv"
    rows = [
        ("q1", "s", 99.0, 1000),
        ("q1", "s", 50.0, 1000),  # second hit of q1 ignored
        ("q2", "s", 97.0, 900),
        ("q3", "s", 90.0, 500),  # < 70% of 1020 -> ignored
        ("q4", "s", 80.0, 50),  # < len_cut -> ignored
    ]
    tsv.write_text("".join(f"{q}\t{s}\t{p}\t{length}\t0\t0\t1\t1\t1\t1\t0\t1\n" for q, s, p, length in rows))
    assert cal_ani(tsv) == pytest.approx(98.0)


def test_cal_ani_no_hits(tmp_path):
    tsv = tmp_path / "empty.tsv"
    tsv.write_text("")
    assert cal_ani(tsv) == 0.0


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
