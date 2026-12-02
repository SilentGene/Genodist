# SPDX-License-Identifier: AGPL-3.0-or-later
"""Percentage Of Conserved Proteins (POCP).

Qin et al. (2014) J Bacteriol 196:2210-2215, doi:10.1128/JB.01688-14:

* a protein of the query genome is *conserved* if it has at least one BLASTP hit in the
  other genome with e-value < 1e-5, sequence identity > 40 % and an alignable region
  > 50 % of the query protein length;
* POCP = (C1 + C2) / (T1 + T2) x 100, where C1 is the number of conserved proteins of
  genome 1 when searched against genome 2 (and vice versa for C2), and T1, T2 are the
  total numbers of proteins in the two genomes.

POCP is symmetric. Qin et al. proposed ~50 % as a genus boundary.
The result table also gives C1 / T1 and C2 / T2 (``conserved_frac1``, ``conserved_frac2``, %).
The thresholds are strict inequalities, as in the paper. The "alignable region" is taken as
the BLAST alignment length (``length``, gaps included) relative to ``qlen``, as in POCP-nf
(https://github.com/hoelzer/pocp), the most widely used implementation, so that results are
directly comparable. (AAI instead uses the query span ``qend - qstart + 1``, as CompareM does;
the two definitions changed the verdict of 12 of 21,307 hits on the test genomes.)
"""

import math
from dataclasses import dataclass
from pathlib import Path

from genodist.core.tables import fmt, parse_float, write_matrix

POCP_MAX_EVALUE = 1e-5
POCP_MIN_IDENTITY = 40.0
POCP_MIN_COVERAGE = 50.0
RESULT_COLUMNS = (
    "genome1", "genome2", "POCP", "conserved1", "conserved2", "proteins1", "proteins2", "conserved_frac1", "conserved_frac2",
)  # fmt: skip


@dataclass(frozen=True)
class PocpResult:
    genome1: str
    genome2: str
    pocp: float  # %
    conserved1: int  # proteins of genome1 conserved in genome2
    conserved2: int
    proteins1: int
    proteins2: int

    @property
    def conserved_frac1(self) -> float:
        """% of the proteins of genome1 conserved in genome2."""
        return 100.0 * self.conserved1 / self.proteins1 if self.proteins1 else math.nan

    @property
    def conserved_frac2(self) -> float:
        return 100.0 * self.conserved2 / self.proteins2 if self.proteins2 else math.nan

    def swapped(self) -> "PocpResult":
        return PocpResult(
            self.genome2, self.genome1, self.pocp, self.conserved2, self.conserved1, self.proteins2, self.proteins1
        )


def conserved_proteins(
    search_tsv: str | Path,
    max_evalue: float = POCP_MAX_EVALUE,
    min_identity: float = POCP_MIN_IDENTITY,
    min_coverage: float = POCP_MIN_COVERAGE,
) -> set[str]:
    """Query proteins with at least one qualifying hit.

    Input uses ``genodist.core.aai.SEARCH_OUTFMT_FIELDS``
    (qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen).
    """
    conserved: set[str] = set()
    with open(search_tsv) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 14 or c[0] in conserved:
                continue
            coverage = int(c[3]) * 100.0 / int(c[12])  # alignment length / query length (POCP-nf)
            if float(c[10]) < max_evalue and float(c[2]) > min_identity and coverage > min_coverage:
                conserved.add(c[0])
    return conserved


def pocp_pair(
    genome1: str,
    genome2: str,
    search_12: str | Path,
    search_21: str | Path,
    proteins1: int,
    proteins2: int,
    max_evalue: float = POCP_MAX_EVALUE,
    min_identity: float = POCP_MIN_IDENTITY,
    min_coverage: float = POCP_MIN_COVERAGE,
) -> PocpResult:
    c1 = len(conserved_proteins(search_12, max_evalue, min_identity, min_coverage))
    c2 = len(conserved_proteins(search_21, max_evalue, min_identity, min_coverage))
    total = proteins1 + proteins2
    pocp = 100.0 * (c1 + c2) / total if total else math.nan
    return PocpResult(genome1, genome2, pocp, c1, c2, proteins1, proteins2)


def _row(r: PocpResult) -> list[str]:
    return [r.genome1, r.genome2, fmt(r.pocp, 4), str(r.conserved1), str(r.conserved2), str(r.proteins1), str(r.proteins2),
            fmt(r.conserved_frac1, 2), fmt(r.conserved_frac2, 2)]  # fmt: skip


def write_pocp_pair(path: str | Path, result: PocpResult) -> None:
    Path(path).write_text("\t".join(_row(result)) + "\n")


def read_pocp_pair(path: str | Path) -> PocpResult:
    v = Path(path).read_text().rstrip("\n").split("\t")
    return PocpResult(v[0], v[1], parse_float(v[2]), int(v[3]), int(v[4]), int(v[5]), int(v[6]))


def write_pocp_tables(results: list[PocpResult], names: list[str], table_path, matrix_path) -> None:
    """Long table with both orientations of every pair, and the symmetric POCP matrix."""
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
    write_matrix({k: r.pocp for k, r in by_pair.items()}, names, matrix_path)
