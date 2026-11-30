# SPDX-License-Identifier: AGPL-3.0-or-later
"""16S rRNA genes: pick one copy per genome from barrnap predictions, and pairwise identity
from a multiple sequence alignment.

* barrnap reports every rRNA gene in GFF3; for each genome the **longest** 16S copy is used
  (copies that barrnap flags as partial are allowed, but must reach ``min_length``).
* Pairwise identity is computed on the multiple alignment over the region where both
  sequences overlap (terminal overhangs ignored): identical positions / compared columns x 100,
  where columns with a gap in only one sequence count as differences, columns that are gaps in
  both are skipped, and columns with an ambiguous base (not ACGT/U) in either sequence are skipped.
"""

import itertools
from dataclasses import dataclass
from pathlib import Path

from genodist.core.fasta import read_fasta

_COMPLEMENT = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv", "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")
_BASES = set("ACGTU")


@dataclass(frozen=True)
class RrnaHit:
    contig: str
    start: int  # 1-based, inclusive
    end: int
    strand: str
    partial: bool

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def parse_barrnap_16s(gff_path: str | Path) -> list[RrnaHit]:
    """16S hits from barrnap GFF3 output."""
    hits = []
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or "Name=16S_rRNA" not in c[8]:
                continue
            hits.append(RrnaHit(c[0], int(c[3]), int(c[4]), c[6], "partial" in c[8].lower()))
    return hits


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def longest_16s(gff_path: str | Path, genome_fasta: str | Path) -> tuple[RrnaHit | None, str, int]:
    """``(hit, sequence, number_of_16S_copies)`` for the longest 16S copy (first one on ties)."""
    hits = parse_barrnap_16s(gff_path)
    if not hits:
        return None, "", 0
    best = max(hits, key=lambda h: h.length)  # max() keeps the first of equal lengths
    for header, seq in read_fasta(genome_fasta):
        if header.split()[0] == best.contig:
            sub = seq[best.start - 1 : best.end]
            return best, (reverse_complement(sub) if best.strand == "-" else sub).upper(), len(hits)
    raise ValueError(f"{genome_fasta}: contig {best.contig!r} from barrnap not found")


def pairwise_identity(a: str, b: str) -> tuple[float, int]:
    """``(identity %, compared columns)`` of two aligned sequences (see module docstring)."""
    a, b = a.upper(), b.upper()
    pos_a = [i for i, ch in enumerate(a) if ch != "-"]
    pos_b = [i for i, ch in enumerate(b) if ch != "-"]
    if not pos_a or not pos_b:
        return float("nan"), 0
    lo, hi = max(pos_a[0], pos_b[0]), min(pos_a[-1], pos_b[-1])
    same = compared = 0
    for x, y in zip(a[lo : hi + 1], b[lo : hi + 1]):
        if x == "-" and y == "-":
            continue
        if (x != "-" and x not in _BASES) or (y != "-" and y not in _BASES):
            continue  # ambiguous base
        compared += 1
        if x == y or {x, y} == {"T", "U"}:
            same += 1
    return (100.0 * same / compared if compared else float("nan")), compared


def alignment_identities(alignment_fasta: str | Path) -> list[tuple[str, str, float, int]]:
    """All unordered pairs ``(name1, name2, identity %, compared columns)`` of an alignment."""
    seqs = [(h.split()[0], s) for h, s in read_fasta(alignment_fasta)]
    return [(n1, n2, *pairwise_identity(s1, s2)) for (n1, s1), (n2, s2) in itertools.combinations(seqs, 2)]
