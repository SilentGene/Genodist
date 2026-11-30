# SPDX-License-Identifier: AGPL-3.0-or-later
"""Marker-gene sets, HMM library filtering and concatenation (offline unit tests)."""

import math

import pytest

from genodist.core.marker_sets import GTDB_PFAM_VERSIONS, MARKER_SETS, MULTI_COPY_POLICY, required_accessions
from genodist.core.markers import (
    assign_markers,
    concatenate,
    hmm_length,
    match_columns,
    parse_tblout,
    protein_identity,
    resolve_multi_copy,
)
from genodist.download import _keep, iter_hmm_records

TBL_HEADER = "# target name  accession  query name  accession  E-value  score  bias ...\n"


def tbl_row(protein, marker_acc, score, evalue=1e-50):
    return f"{protein} - name {marker_acc} {evalue} {score} 0.0 {evalue} {score} 0.0 1.0 1 0 0 1 1 1 1 -\n"


def test_marker_sets():
    assert {k: len(v) for k, v in MARKER_SETS.items()} == {"bac120": 120, "ar53": 53, "ubcg": 92, "cog27": 27, "cog25": 25}
    for markers in MARKER_SETS.values():
        assert len({m.id for m in markers}) == len(markers)  # no duplicates within a set
    assert len(required_accessions("pfam")) == 19 and len(required_accessions("cog27")) == 27
    # UBCG uses Pfam only where it lists no TIGRFAM model
    assert sorted(m.name for m in MARKER_SETS["ubcg"] if m.source == "pfam") == [
        "pgk", "rplE", "rplJ", "rplW", "rpsH", "rpsI"
    ]  # fmt: skip
    assert GTDB_PFAM_VERSIONS["PF00380"] == "PF00380.20"
    # COG0480 (FusA) and COG5257 (eIF-2 gamma) are the two markers Moody et al. drop for their 25-marker set
    cog27, cog25 = ({m.id for m in MARKER_SETS[k]} for k in ("cog27", "cog25"))
    assert cog27 - cog25 == {"COG0480", "COG5257"}
    assert MULTI_COPY_POLICY["bac120"] == MULTI_COPY_POLICY["ar53"] == "gtdb"
    assert MULTI_COPY_POLICY["ubcg"] == MULTI_COPY_POLICY["cog25"] == "best"


def test_assign_markers(tmp_path):
    tbl = tmp_path / "g.tbl"
    tbl.write_text(
        TBL_HEADER
        + tbl_row("p1", "TIGR00001.1", 300)
        + tbl_row("p1", "TIGR00002.1", 350)  # p1 is assigned to its best marker only
        + tbl_row("p2", "TIGR00001.1", 200)
        + tbl_row("p3", "TIGR00001.1", 250)
        + tbl_row("p4", "TIGR99999.1", 999)  # not in the set
    )
    assert parse_tblout(tbl)[0] == ("p1", "TIGR00001", 300.0, 1e-50)
    hits = assign_markers([tbl], ["TIGR00001", "TIGR00002", "TIGR00003"])
    assert hits["TIGR00002"].protein == "p1"
    assert (hits["TIGR00001"].protein, hits["TIGR00001"].copies) == ("p3", 2)
    assert "TIGR00003" not in hits
    assert hits["TIGR00001"].proteins == ("p3", "p2")


def test_resolve_multi_copy():
    from genodist.core.markers import MarkerHit

    hits = {
        "M1": MarkerHit("M1", "a", 100, 1e-30, 1, ("a",)),
        "M2": MarkerHit("M2", "b", 90, 1e-30, 2, ("b", "c")),  # identical copies
        "M3": MarkerHit("M3", "d", 80, 1e-30, 2, ("d", "e")),  # different copies
    }
    seqs = {"a": "MKV", "b": "MAA", "c": "MAA", "d": "MCC", "e": "MCD"}
    kept, dropped = resolve_multi_copy(hits, seqs, "gtdb")
    assert sorted(kept) == ["M1", "M2"] and dropped == ["M3"]  # as GTDB-Tk
    kept, dropped = resolve_multi_copy(hits, seqs, "best")
    assert sorted(kept) == ["M1", "M2", "M3"] and dropped == [] and kept["M3"].protein == "d"
    with pytest.raises(ValueError):
        resolve_multi_copy(hits, seqs, "other")


def test_match_columns_and_concatenate(tmp_path):
    a2m = tmp_path / "m.a2m"
    a2m.write_text(">g1\nAC-Dkl.E\n>g2\nACQD...E\n")  # lower case / '.' = insert states
    cols = match_columns(a2m)
    assert cols == {"g1": "AC-DE", "g2": "ACQDE"}
    aln, present = concatenate([(5, cols), (3, {"g2": "MMM"})], ["g1", "g2", "g3"])
    assert aln == {"g1": "AC-DE---", "g2": "ACQDEMMM", "g3": "--------"}
    assert present == {"g1": 1, "g2": 2, "g3": 0}
    with pytest.raises(ValueError):
        concatenate([(4, cols)], ["g1"])


def test_protein_identity():
    assert protein_identity("ACDE-F", "ACDKGF") == (80.0, 5)  # gap column skipped
    assert protein_identity("ACXE", "ACDE") == (100.0, 3)  # ambiguous residue skipped
    assert math.isnan(protein_identity("----", "ACDE")[0])


HMM = """HMMER3/f [3.3 | Nov 2019]
NAME  {name}
ACC   {acc}
LENG  {leng}
HMM          A        C
//
"""


def test_hmm_library_filter(tmp_path):
    lib = HMM.format(name="a", acc="PF00380.20", leng=3) + HMM.format(name="b", acc="PF99999.1", leng=7)
    records = list(iter_hmm_records(lib.splitlines(keepends=True)))
    assert [acc for acc, _ in records] == ["PF00380", "PF99999"]
    assert hmm_length(records[1][1]) == 7
    out = tmp_path / "pfam.hmm"
    assert _keep(iter(records), {"PF00380"}, out) == {"PF00380": "PF00380.20"}
    assert out.read_text().count("//") == 1
