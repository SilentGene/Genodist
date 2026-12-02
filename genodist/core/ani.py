# SPDX-License-Identifier: AGPL-3.0-or-later
"""Average Nucleotide Identity.

ANIb follows Goris et al. (2007) Int J Syst Evol Microbiol 57:81-91 as implemented in
JSpecies / pyani (``pyani.anib.parse_blast_tab``):

* the query genome is cut into consecutive 1020 nt fragments (tails kept);
* fragments are searched with blastn against the reference genome;
* for each fragment the first hit with
  ``(length - gaps) / qlen > 0.7`` (alignable region) and
  ``(length - gaps - mismatch) / qlen > 0.3`` (identity recalculated over the whole fragment)
  is kept;
* ANI is the mean BLAST percent identity of the kept hits;
* the alignment fraction (AF) is the sum of their ``length - gaps`` over the query genome length.

Result table: ``AF`` (= ``AF1``) is the fraction of genome1 aligned to genome2 in this direction;
``AF2`` is the fraction of genome2 aligned to genome1, from the reverse direction.

ANIb is directional (query vs reference); both directions are computed.
"""

import csv
import math
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from genodist.core.tables import fmt as _fmt
from genodist.core.tables import parse_float, write_matrix

ANIB_FRAGMENT_LENGTH = 1020
ANIB_MIN_COVERAGE = 0.7
ANIB_MIN_IDENTITY = 0.3
# Column order matters for parse_anib_blast()
ANIB_BLASTN_OUTFMT = "6 qseqid sseqid length mismatch pident nident qlen slen qstart qend sstart send positive ppos gaps"
ANIB_BLASTN_ARGS = "-task blastn -xdrop_gap_final 150 -dust no -evalue 1e-15 -max_target_seqs 1"

RESULT_COLUMNS = ("genome1", "genome2", "ANI", "AF", "AF1", "AF2")


@dataclass(frozen=True)
class AniResult:
    """ANI of ``query`` against ``reference``.

    ``ani`` is a percentage, or NaN when nothing aligned / not reported.
    ``af`` is the percentage of the query genome covered by the alignments used.
    """

    query: str
    reference: str
    ani: float
    af: float


def parse_anib_blast(
    blast_tab: str | Path,
    query_length: int,
    min_coverage: float = ANIB_MIN_COVERAGE,
    min_identity: float = ANIB_MIN_IDENTITY,
) -> tuple[float, float, int]:
    """Return ``(ani_percent, af_percent, n_fragments_used)`` from ANIb blastn output.

    ``blast_tab`` must use :data:`ANIB_BLASTN_OUTFMT`. ``ani_percent`` is NaN if no fragment passes.
    """
    n = 0
    pid_sum = 0.0
    aligned = 0
    for cols in anib_fragment_hits(blast_tab, min_coverage, min_identity):
        n += 1
        pid_sum += float(cols[4])
        aligned += int(cols[2]) - int(cols[14])
    if not n:
        return math.nan, 0.0, 0
    af = 100.0 * aligned / query_length if query_length > 0 else 0.0
    return pid_sum / n, af, n


def anib_fragment_hits(
    blast_tab: str | Path,
    min_coverage: float = ANIB_MIN_COVERAGE,
    min_identity: float = ANIB_MIN_IDENTITY,
) -> Iterator[list[str]]:
    """The hit used for each fragment (first passing hit), as split :data:`ANIB_BLASTN_OUTFMT` columns."""
    used: set[str] = set()
    with open(blast_tab) as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 15:
                continue
            qseqid = cols[0]
            if qseqid in used:
                continue  # keep only the first passing hit of each fragment
            length, mismatch, qlen, gaps = int(cols[2]), int(cols[3]), int(cols[6]), int(cols[14])
            aln_len = length - gaps
            if aln_len / qlen > min_coverage and (aln_len - mismatch) / qlen > min_identity:
                used.add(qseqid)
                yield cols


def parse_skani_edges(path: str | Path, file_to_name: dict[str, str]) -> list[AniResult]:
    """Results of ``skani triangle -E`` (both directions per reported pair).

    skani reports one symmetric ANI per pair with an AF for each genome; pairs below its
    screening threshold (~80% ANI) or minimum AF are absent from the output.
    """
    results = []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ref, qry = file_to_name[row["Ref_file"]], file_to_name[row["Query_file"]]
            ani = float(row["ANI"])
            results.append(AniResult(qry, ref, ani, float(row["Align_fraction_query"])))
            results.append(AniResult(ref, qry, ani, float(row["Align_fraction_ref"])))
    return results


def write_ani_pair(path: str | Path, result: AniResult) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join([result.query, result.reference, _fmt(result.ani, 4), _fmt(result.af, 2)]) + "\n")


def read_ani_pair(path: str | Path) -> AniResult:
    q, r, ani, af = Path(path).read_text().rstrip("\n").split("\t")
    return AniResult(q, r, parse_float(ani), parse_float(af))


def write_ani_tables(results: list[AniResult], names: list[str], table_path, matrix_path) -> None:
    """Write the long table (all ordered pairs) and the square ANI matrix.

    Pairs without a result are written as NA; the matrix diagonal is 100.
    Matrix rows are the query (genome1), columns the reference (genome2).
    """
    by_pair = {(r.query, r.reference): r for r in results}
    with open(table_path, "w") as fh:
        fh.write("\t".join(RESULT_COLUMNS) + "\n")
        for q in names:
            for ref in names:
                if q == ref:
                    continue
                r = by_pair.get((q, ref), AniResult(q, ref, math.nan, math.nan))
                back = by_pair.get((ref, q))
                af2 = _fmt(back.af if back else math.nan, 2)
                fh.write(f"{q}\t{ref}\t{_fmt(r.ani, 4)}\t{_fmt(r.af, 2)}\t{_fmt(r.af, 2)}\t{af2}\n")
    write_matrix({k: r.ani for k, r in by_pair.items()}, names, matrix_path)
