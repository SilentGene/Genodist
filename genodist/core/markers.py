# SPDX-License-Identifier: AGPL-3.0-or-later
"""Marker-gene phylogenomics: pick marker proteins from hmmsearch results, build a
concatenated alignment and compute pairwise identities.

Hit assignment (as in GTDB-Tk's top-hit logic): every protein is assigned only to the marker
it scores best against; the number of proteins assigned to a marker is its copy number.
Multi-copy markers are resolved by :func:`resolve_multi_copy`: policy ``"best"`` uses the
highest-scoring copy; policy ``"gtdb"`` (GTDB-Tk, ``CopyNumberFile.get_single_copy_hits``) keeps a
multi-copy marker only if all copies have identical sequences and otherwise treats it as missing. Each marker is aligned to its HMM
with ``hmmalign``; only match-state columns are kept, so every marker alignment has the length
of its model and missing markers are filled with gaps in the concatenation.
"""

import itertools
from dataclasses import dataclass
from pathlib import Path

from genodist.core.fasta import read_fasta

_AMBIGUOUS = set("XBZJUO*")


@dataclass(frozen=True)
class MarkerHit:
    marker: str
    protein: str
    score: float
    evalue: float
    copies: int
    proteins: tuple[str, ...] = ()  # all assigned proteins, best first


def parse_tblout(path: str | Path) -> list[tuple[str, str, float, float]]:
    """``(protein, marker accession without version, full-sequence score, e-value)`` from ``--tblout``."""
    hits = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.split()
            acc = c[3] if c[3] != "-" else c[2]
            hits.append((c[0], acc.split(".")[0], float(c[5]), float(c[4])))
    return hits


def assign_markers(tblouts: list[str | Path], markers: list[str]) -> dict[str, MarkerHit]:
    """Best protein per marker after assigning each protein to its best-scoring marker."""
    wanted = set(markers)
    best_for_protein: dict[str, tuple[str, float, float]] = {}
    for path in tblouts:
        for protein, marker, score, evalue in parse_tblout(path):
            if marker not in wanted:
                continue
            prev = best_for_protein.get(protein)
            if prev is None or score > prev[1]:
                best_for_protein[protein] = (marker, score, evalue)
    by_marker: dict[str, list[tuple[float, float, str]]] = {}
    for protein, (marker, score, evalue) in best_for_protein.items():
        by_marker.setdefault(marker, []).append((score, evalue, protein))
    result = {}
    for marker, hits in by_marker.items():
        hits.sort(key=lambda h: (-h[0], h[1], h[2]))  # highest score; deterministic ties
        score, evalue, protein = hits[0]
        result[marker] = MarkerHit(marker, protein, score, evalue, len(hits), tuple(h[2] for h in hits))
    return result


def resolve_multi_copy(
    hits: dict[str, MarkerHit], sequences: dict[str, str], policy: str
) -> tuple[dict[str, MarkerHit], list[str]]:
    """Apply the multi-copy policy; returns (markers kept, markers dropped)."""
    if policy not in ("best", "gtdb"):
        raise ValueError(f"unknown multi-copy policy {policy!r}")
    kept, dropped = {}, []
    for marker, hit in hits.items():
        if policy == "gtdb" and hit.copies > 1 and len({sequences[p] for p in hit.proteins}) > 1:
            dropped.append(marker)
        else:
            kept[marker] = hit
    return kept, sorted(dropped)


def match_columns(a2m_path: str | Path) -> dict[str, str]:
    """Sequences of an ``hmmalign --outformat A2M`` alignment reduced to match states (upper case and '-')."""
    return {h.split()[0]: "".join(ch for ch in s if ch.isupper() or ch == "-") for h, s in read_fasta(a2m_path)}


def concatenate(
    per_marker: list[tuple[int, dict[str, str]]], genomes: list[str]
) -> tuple[dict[str, str], dict[str, int]]:
    """Concatenate ``[(model_length, {genome: aligned seq})]``; returns (alignment, markers present per genome)."""
    parts: dict[str, list[str]] = {g: [] for g in genomes}
    present = dict.fromkeys(genomes, 0)
    for length, seqs in per_marker:
        for g in genomes:
            s = seqs.get(g)
            if s is None:
                parts[g].append("-" * length)
            else:
                if len(s) != length:
                    raise ValueError(f"aligned length {len(s)} != model length {length} for genome {g}")
                parts[g].append(s)
                present[g] += 1
    return {g: "".join(p) for g, p in parts.items()}, present


def protein_identity(a: str, b: str) -> tuple[float, int]:
    """``(identity %, compared columns)`` over columns where both sequences have an unambiguous residue."""
    same = compared = 0
    for x, y in zip(a.upper(), b.upper()):
        if x == "-" or y == "-" or x in _AMBIGUOUS or y in _AMBIGUOUS:
            continue
        compared += 1
        same += x == y
    return (100.0 * same / compared if compared else float("nan")), compared


def alignment_identities(alignment: dict[str, str]) -> list[tuple[str, str, float, int]]:
    return [(a, b, *protein_identity(alignment[a], alignment[b])) for a, b in itertools.combinations(alignment, 2)]


def hmm_length(hmm_text: str) -> int:
    return int(next(line.split()[1] for line in hmm_text.splitlines() if line.startswith("LENG ")))
