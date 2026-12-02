# SPDX-License-Identifier: AGPL-3.0-or-later
"""Average Amino-acid Identity from reciprocal best hits (RBH).

Follows CompareM (``comparem aai_wf``; Parks, https://github.com/dparks1134/CompareM), the
widely used implementation of the Konstantinidis & Tiedje (2005) approach:

* a hit is valid if percent identity >= ``min_identity`` (default 30), the query alignment
  span ``(qend - qstart + 1) / qlen`` >= ``min_coverage`` % (default 70) and
  e-value <= ``max_evalue``;
* for each protein, the valid hit(s) with the highest bitscore are its best hits (ties kept);
* proteins A and B are orthologs if each is a best hit of the other (one RBH per protein);
* the identity of an RBH is the mean of the A->B and B->A identities;
* AAI is the mean (and SD, population) of RBH identities;
* OF (orthologous fraction) = number of RBHs / min(proteins in A, proteins in B) x 100;
  OF1 and OF2 = number of RBHs / proteins of genome1 (genome2) x 100.

AAI is symmetric, so each unordered genome pair is computed once.
"""

import math
import statistics
from dataclasses import dataclass
from pathlib import Path

from genodist.core.tables import fmt, parse_float, write_matrix

AAI_MIN_IDENTITY = 30.0
AAI_MIN_COVERAGE = 70.0
AAI_MAX_EVALUE = 1e-5
# Tabular output fields for blastp and diamond (both accept this list after "6")
SEARCH_OUTFMT_FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
RESULT_COLUMNS = ("genome1", "genome2", "AAI", "SD", "orthologs", "proteins1", "proteins2", "OF", "OF1", "OF2")


@dataclass(frozen=True)
class Hit:
    subject: str
    identity: float
    coverage: float
    evalue: float
    bitscore: float


@dataclass(frozen=True)
class AaiResult:
    genome1: str
    genome2: str
    aai: float  # % (NaN if no orthologs)
    sd: float
    orthologs: int
    proteins1: int
    proteins2: int
    of: float  # % orthologous fraction

    @property
    def of1(self) -> float:
        """% of the proteins of genome1 that have an ortholog in genome2."""
        return 100.0 * self.orthologs / self.proteins1 if self.proteins1 else math.nan

    @property
    def of2(self) -> float:
        return 100.0 * self.orthologs / self.proteins2 if self.proteins2 else math.nan

    def swapped(self) -> "AaiResult":
        return AaiResult(
            self.genome2, self.genome1, self.aai, self.sd, self.orthologs, self.proteins2, self.proteins1, self.of
        )


def best_hits(
    search_tsv: str | Path,
    min_identity: float = AAI_MIN_IDENTITY,
    min_coverage: float = AAI_MIN_COVERAGE,
    max_evalue: float = AAI_MAX_EVALUE,
) -> dict[str, list[Hit]]:
    """Valid hits with the highest bitscore for every query (ties kept), from SEARCH_OUTFMT_FIELDS output."""
    best: dict[str, list[Hit]] = {}
    with open(search_tsv) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 14:
                continue
            identity, evalue = float(c[2]), float(c[10])
            coverage = (int(c[7]) - int(c[6]) + 1) * 100.0 / int(c[12])
            if identity < min_identity or coverage < min_coverage or evalue > max_evalue:
                continue
            hit = Hit(c[1], identity, coverage, evalue, float(c[11]))
            prev = best.get(c[0])
            if prev is None or hit.bitscore > prev[0].bitscore:
                best[c[0]] = [hit]
            elif hit.bitscore == prev[0].bitscore and all(h.subject != hit.subject for h in prev):
                prev.append(hit)
    return best


def reciprocal_best_hits(hits_ab: dict[str, list[Hit]], hits_ba: dict[str, list[Hit]]) -> list[tuple[str, str, float]]:
    """``(protein_a, protein_b, mean identity)`` for each RBH (at most one per protein of A)."""
    rbh = []
    for query, hits in hits_ab.items():
        for hit in hits:
            back = next((h for h in hits_ba.get(hit.subject, []) if h.subject == query), None)
            if back is not None:
                rbh.append((query, hit.subject, 0.5 * (hit.identity + back.identity)))
                break
    return rbh


def aai_pair(
    genome1: str,
    genome2: str,
    search_12: str | Path,
    search_21: str | Path,
    proteins1: int,
    proteins2: int,
    min_identity: float = AAI_MIN_IDENTITY,
    min_coverage: float = AAI_MIN_COVERAGE,
    max_evalue: float = AAI_MAX_EVALUE,
) -> AaiResult:
    rbh = reciprocal_best_hits(
        best_hits(search_12, min_identity, min_coverage, max_evalue),
        best_hits(search_21, min_identity, min_coverage, max_evalue),
    )
    identities = [x[2] for x in rbh]
    n = len(identities)
    aai = statistics.fmean(identities) if n else math.nan
    sd = statistics.pstdev(identities) if n >= 2 else 0.0
    denom = min(proteins1, proteins2)
    of = 100.0 * n / denom if denom else 0.0
    return AaiResult(genome1, genome2, aai, sd, n, proteins1, proteins2, of)


def _row(r: AaiResult) -> list[str]:
    return [r.genome1, r.genome2, fmt(r.aai, 4), fmt(r.sd, 4), str(r.orthologs), str(r.proteins1), str(r.proteins2), fmt(r.of, 2), fmt(r.of1, 2), fmt(r.of2, 2)]


def write_aai_pair(path: str | Path, result: AaiResult) -> None:
    Path(path).write_text("\t".join(_row(result)) + "\n")


def read_aai_pair(path: str | Path) -> AaiResult:
    v = Path(path).read_text().rstrip("\n").split("\t")
    return AaiResult(v[0], v[1], parse_float(v[2]), parse_float(v[3]), int(v[4]), int(v[5]), int(v[6]), parse_float(v[7]))


def write_aai_tables(results: list[AaiResult], names: list[str], table_path, matrix_path) -> None:
    """Long table with both orientations of every pair, and the (symmetric) AAI matrix."""
    by_pair = {}
    for r in results:
        by_pair[(r.genome1, r.genome2)] = r
        by_pair[(r.genome2, r.genome1)] = r.swapped()
    with open(table_path, "w") as fh:
        fh.write("\t".join(RESULT_COLUMNS) + "\n")
        for a in names:
            for b in names:
                if a != b and (a, b) in by_pair:
                    fh.write("\t".join(_row(by_pair[(a, b)])) + "\n")
    write_matrix({k: r.aai for k, r in by_pair.items()}, names, matrix_path)

