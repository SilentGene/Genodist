# SPDX-License-Identifier: AGPL-3.0-or-later
import math

import pytest

from genodist.core.pocp import (
    PocpResult,
    conserved_proteins,
    pocp_pair,
    read_pocp_pair,
    write_pocp_pair,
    write_pocp_tables,
)


def row(q, s, pident, qstart, qend, qlen, evalue=1e-30, bitscore=100, length=None):
    # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen
    length = qend - qstart + 1 if length is None else length
    return f"{q}\t{s}\t{pident}\t{length}\t0\t0\t{qstart}\t{qend}\t1\t100\t{evalue}\t{bitscore}\t{qlen}\t100\n"


def test_conserved_proteins_thresholds_are_strict(tmp_path):
    tsv = tmp_path / "ab.tsv"
    tsv.write_text(
        row("a1", "b1", 41, 1, 51, 100)  # 41% id, 51% aligned -> conserved
        + row("a1", "b2", 90, 1, 100, 100)  # second hit of a1: counted once
        + row("a2", "b1", 40, 1, 100, 100)  # identity == 40 -> not > 40
        + row("a3", "b1", 90, 1, 50, 100)  # alignable region == 50% -> not > 50
        + row("a4", "b1", 90, 1, 100, 100, evalue=1e-5)  # e-value == 1e-5 -> not < 1e-5
        + row("a5", "b1", 30, 1, 100, 100)  # first hit fails ...
        + row("a5", "b3", 60, 21, 80, 100)  # ... a later hit qualifies (60% aligned)
    )
    assert conserved_proteins(tsv) == {"a1", "a5"}


def test_alignable_region_uses_alignment_length(tmp_path):
    """As in POCP-nf: alignment length (with gaps) / qlen, not the query span."""
    tsv = tmp_path / "ab.tsv"
    tsv.write_text(
        row("a1", "b1", 90, 1, 48, 100, length=55)  # span 48% but alignment length 55% -> conserved
        + row("a2", "b1", 90, 1, 60, 100, length=50)  # alignment length exactly 50% -> not conserved
    )
    assert conserved_proteins(tsv) == {"a1"}


def test_pocp_pair(tmp_path):
    ab, ba = tmp_path / "ab.tsv", tmp_path / "ba.tsv"
    ab.write_text(row("a1", "b1", 80, 1, 100, 100) + row("a2", "b2", 80, 1, 100, 100))
    ba.write_text(row("b1", "a1", 80, 1, 100, 100))
    r = pocp_pair("A", "B", ab, ba, proteins1=4, proteins2=6)
    assert (r.conserved1, r.conserved2) == (2, 1)
    assert r.pocp == pytest.approx(100 * 3 / 10)
    assert (r.conserved_frac1, r.conserved_frac2) == pytest.approx((50.0, 100 / 6))
    assert r.swapped() == PocpResult("B", "A", r.pocp, 1, 2, 6, 4)


def test_pocp_empty(tmp_path):
    e = tmp_path / "e.tsv"
    e.write_text("")
    assert pocp_pair("A", "B", e, e, 3, 3).pocp == 0
    assert math.isnan(pocp_pair("A", "B", e, e, 0, 0).pocp)


def test_pocp_tables(tmp_path):
    r = PocpResult("a", "b", 30.0, 2, 1, 4, 6)
    p = tmp_path / "p.tsv"
    write_pocp_pair(p, r)
    assert read_pocp_pair(p) == r
    table, matrix = tmp_path / "t.tsv", tmp_path / "m.tsv"
    write_pocp_tables([r], ["a", "b"], table, matrix)
    lines = table.read_text().splitlines()
    assert lines[0] == "genome1\tgenome2\tPOCP\tconserved1\tconserved2\tproteins1\tproteins2\tconserved_frac1\tconserved_frac2"
    assert lines[2] == "b\ta\t30.0000\t1\t2\t6\t4\t16.67\t50.00"
    assert matrix.read_text().splitlines()[1] == "a\t100\t30.0000"
