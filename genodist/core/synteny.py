# SPDX-License-Identifier: AGPL-3.0-or-later
"""Genome-to-genome alignment segments and the data behind the comparison plots.

Pure Python (plus numpy/scipy through :mod:`genodist.core.tree`) so that the command-line tool
(matplotlib) and the web tool (SVG) draw the same things from the same code.

Segments come from data the analyses already produce:

* ANIb: every 1020 nt query fragment's hit in the reference (the hit ANIb uses);
* skani mode: minimap2 (``-x asm20``) whole-genome alignments (PAF), only for the plotted pairs;
* AAI / POCP: reciprocal best hits (CompareM rules, AAI thresholds) placed at the genes'
  coordinates (Prodigal headers ``>contig_N # start # end # strand # ...``).

A :class:`Segment` maps a stretch of the *query* genome onto the *reference* genome; coordinates
are 1-based and inclusive, ``start <= end`` on both sides, and ``strand`` is ``-`` when the query
stretch matches the reverse complement of the reference stretch.

Plot data (:func:`dotplot_data`, :func:`profile_data`, :func:`linear_data`) place contigs one after
another on a single axis. Contigs of the first (reference) genome keep their FASTA order; contigs
of the other genome are sorted by where they match the reference (length-weighted median), so that
draft genomes give readable plots. Contigs are not reverse-complemented.
"""

import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from genodist.core.ani import ANIB_FRAGMENT_LENGTH, anib_fragment_hits
from genodist.core.fasta import read_fasta

# Synteny plots are made automatically for up to this many genomes (otherwise only with a reference)
SYNTENY_MAX_GENOMES = 6
# Neighbouring alignments closer than this (on both genomes, bp) are merged into one block
ANI_BLOCK_GAP = 5000
GENE_BLOCK_GAP = 10000
# Bins of the identity profile: about this many per reference genome, at least 1 kb
PROFILE_BINS = 500
PLOT_POLICIES = ("auto", "always", "never")
SEGMENT_COLUMNS = ("query_contig", "query_start", "query_end", "ref_contig", "ref_start", "ref_end", "strand", "identity")


@dataclass(frozen=True)
class Contig:
    name: str
    length: int


@dataclass(frozen=True)
class Segment:
    q_contig: str
    q_start: int
    q_end: int
    r_contig: str
    r_start: int
    r_end: int
    strand: str  # "+" or "-"
    identity: float  # %

    def swapped(self) -> "Segment":
        return Segment(self.r_contig, self.r_start, self.r_end, self.q_contig, self.q_start, self.q_end,
                       self.strand, self.identity)  # fmt: skip


@dataclass(frozen=True)
class Gene:
    contig: str
    start: int
    end: int
    strand: int  # 1 or -1


# ------------------------------------------------------------------ contigs ---
def read_contigs(fasta: str | Path) -> list[Contig]:
    """Contigs of a genome FASTA (name = first word of the header), in file order."""
    return [Contig(h.split()[0] if h.split() else "", len(s)) for h, s in read_fasta(fasta)]


def write_contigs(path: str | Path, contigs: list[Contig]) -> None:
    with open(path, "w") as fh:
        fh.write("contig\tlength\n")
        for c in contigs:
            fh.write(f"{c.name}\t{c.length}\n")


def read_contigs_table(path: str | Path) -> list[Contig]:
    with open(path) as fh:
        next(fh)
        return [Contig(n, int(x)) for n, x in (line.rstrip("\n").split("\t") for line in fh if line.strip())]


def offsets(contigs: list[Contig]) -> dict[str, int]:
    """0-based start of every contig when the contigs are laid end to end in the given order."""
    out, pos = {}, 0
    for c in contigs:
        out[c.name] = pos
        pos += c.length
    return out


class _ContigResolver:
    """Map a sequence ID reported by BLAST/minimap2 to a contig name.

    BLAST reports the first word of the header for databases built without -parse_seqids, but
    rewrites some ID styles (e.g. ``gi|1|ref|NC_1|``); fall back to containment, then to length.
    """

    def __init__(self, contigs: list[Contig]):
        self.names = {c.name for c in contigs}
        self.contigs = contigs
        self.cache: dict[tuple[str, int], str] = {}

    def __call__(self, seqid: str, length: int) -> str:
        if seqid in self.names:
            return seqid
        key = (seqid, length)
        if key not in self.cache:
            hits = [c.name for c in self.contigs if seqid in c.name or c.name in seqid]
            if len(hits) != 1:
                hits = [c.name for c in self.contigs if c.length == length]
            if len(hits) != 1:
                raise ValueError(f"cannot match sequence {seqid!r} (length {length}) to a contig")
            self.cache[key] = hits[0]
        return self.cache[key]


# ----------------------------------------------------------------- segments ---
def fragment_origins(contigs: list[Contig], fragment_length: int = ANIB_FRAGMENT_LENGTH) -> list[tuple[str, int]]:
    """``(contig, 0-based start)`` of every ANIb fragment, in the order of ``fasta.fragment_genome``."""
    return [(c.name, start) for c in contigs for start in range(0, c.length, fragment_length)]


def anib_segments(
    blast_tab: str | Path,
    query_contigs: list[Contig],
    reference_contigs: list[Contig],
    fragment_length: int = ANIB_FRAGMENT_LENGTH,
) -> list[Segment]:
    """One segment per fragment used by ANIb (identity = BLAST pident, as averaged by ANIb)."""
    origins = fragment_origins(query_contigs, fragment_length)
    resolve = _ContigResolver(reference_contigs)
    segments = []
    for c in anib_fragment_hits(blast_tab):
        contig, start = origins[int(c[0].removeprefix("frag")) - 1]
        qs, qe, ss, se = int(c[8]), int(c[9]), int(c[10]), int(c[11])
        segments.append(Segment(contig, start + qs, start + qe, resolve(c[1], int(c[7])),
                                min(ss, se), max(ss, se), "+" if ss <= se else "-", float(c[4])))  # fmt: skip
    return segments


def paf_segments(paf: str | Path) -> list[Segment]:
    """Primary alignments of a minimap2 PAF file (query = query genome, target = reference).

    Identity = matching bases / alignment columns (BLAST-like identity; needs ``minimap2 -c``).
    """
    segments = []
    with open(paf) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12 or "tp:A:S" in c[12:]:
                continue
            block = int(c[10])
            if block == 0:
                continue
            segments.append(Segment(c[0], int(c[2]) + 1, int(c[3]), c[5], int(c[7]) + 1, int(c[8]), c[4],
                                    100.0 * int(c[9]) / block))  # fmt: skip
    return segments


def write_segments(path: str | Path, segments: list[Segment]) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(SEGMENT_COLUMNS) + "\n")
        for s in segments:
            fh.write(f"{s.q_contig}\t{s.q_start}\t{s.q_end}\t{s.r_contig}\t{s.r_start}\t{s.r_end}\t{s.strand}\t{s.identity:.3f}\n")


def read_segments(path: str | Path) -> list[Segment]:
    out = []
    with open(path) as fh:
        next(fh)
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) == 8:
                out.append(Segment(c[0], int(c[1]), int(c[2]), c[3], int(c[4]), int(c[5]), c[6], float(c[7])))
    return out


# -------------------------------------------------------------------- genes ---
_PRODIGAL_HEADER = re.compile(r"^(\S+)_\d+\s+#\s+(\d+)\s+#\s+(\d+)\s+#\s+(-?1)\s+#")


def prodigal_genes(faa: str | Path) -> list[Gene] | None:
    """Gene coordinates from Prodigal-style protein headers, numbered like ``fasta.prepare_proteins``
    (``p1`` = first non-empty protein); ``None`` if any header has no coordinates."""
    genes = []
    for header, seq in read_fasta(faa):
        if not seq.rstrip("*"):
            continue  # dropped by prepare_proteins
        m = _PRODIGAL_HEADER.match(header)
        if m is None:
            return None
        genes.append(Gene(m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))))
    return genes


def has_gene_coordinates(faa: str | Path, check: int = 20) -> bool:
    """Quick check of the first ``check`` headers for Prodigal-style coordinates."""
    n = 0
    for header, _ in read_fasta(faa):
        if _PRODIGAL_HEADER.match(header) is None:
            return False
        n += 1
        if n >= check:
            break
    return n > 0


def write_genes(path: str | Path, genes: list[Gene]) -> None:
    with open(path, "w") as fh:
        fh.write("protein\tcontig\tstart\tend\tstrand\n")
        for i, g in enumerate(genes, 1):
            fh.write(f"p{i}\t{g.contig}\t{g.start}\t{g.end}\t{g.strand}\n")


def read_genes(path: str | Path) -> dict[str, Gene]:
    with open(path) as fh:
        next(fh)
        rows = (line.rstrip("\n").split("\t") for line in fh if line.strip())
        return {r[0]: Gene(r[1], int(r[2]), int(r[3]), int(r[4])) for r in rows}


def gene_contigs(genes: dict[str, Gene] | list[Gene]) -> list[Contig]:
    """Contigs implied by gene coordinates (length = last gene end), when no genome sequence is available."""
    ends: dict[str, int] = {}
    for g in genes.values() if isinstance(genes, dict) else genes:
        ends[g.contig] = max(ends.get(g.contig, 0), g.end)
    return [Contig(n, x) for n, x in ends.items()]


def rbh_segments(
    rbh: list[tuple[str, str, float]], query_genes: dict[str, Gene], reference_genes: dict[str, Gene]
) -> list[Segment]:
    """Segments for reciprocal best hits ``(query protein, reference protein, identity)``."""
    out = []
    for q, r, identity in rbh:
        a, b = query_genes[q], reference_genes[r]
        out.append(Segment(a.contig, a.start, a.end, b.contig, b.start, b.end,
                           "+" if a.strand == b.strand else "-", identity))  # fmt: skip
    return out


# ----------------------------------------------------------- arrangement ---
def order_contigs(contigs: list[Contig], segments: list[Segment], reference_offsets: dict[str, int]) -> list[Contig]:
    """Sort query contigs by the length-weighted median reference position of their segments.

    Contigs without segments go last, in their original order.
    """
    positions: dict[str, list[tuple[float, int]]] = {}
    for s in segments:
        if s.r_contig in reference_offsets:
            mid = reference_offsets[s.r_contig] + (s.r_start + s.r_end) / 2
            positions.setdefault(s.q_contig, []).append((mid, s.q_end - s.q_start + 1))

    def key(item):
        i, c = item
        pos = positions.get(c.name)
        if not pos:
            return (1, 0.0, i)
        pos.sort()
        half, acc = sum(w for _, w in pos) / 2, 0
        for mid, w in pos:
            acc += w
            if acc >= half:
                return (0, mid, i)
        return (0, pos[-1][0], i)

    return [c for _, c in sorted(enumerate(contigs), key=key)]


def merge_blocks(segments: list[Segment], max_gap: int) -> list[Segment]:
    """Merge collinear neighbouring segments (same contigs and strand, gaps <= ``max_gap`` on both
    genomes) into blocks; block identity is the query-length-weighted mean."""
    blocks: list[Segment] = []
    weights: list[float] = []
    for s in sorted(segments, key=lambda s: (s.q_contig, s.q_start, s.q_end)):
        w = s.q_end - s.q_start + 1
        if blocks:
            b = blocks[-1]
            r_gap = s.r_start - b.r_end if s.strand == "+" else b.r_start - s.r_end
            if (s.q_contig == b.q_contig and s.r_contig == b.r_contig and s.strand == b.strand
                    and -max_gap <= s.q_start - b.q_end <= max_gap and -max_gap <= r_gap <= max_gap):  # fmt: skip
                total = weights[-1] + w
                identity = (b.identity * weights[-1] + s.identity * w) / total
                blocks[-1] = Segment(b.q_contig, b.q_start, max(b.q_end, s.q_end), b.r_contig,
                                     min(b.r_start, s.r_start), max(b.r_end, s.r_end), b.strand, identity)  # fmt: skip
                weights[-1] = total
                continue
        blocks.append(s)
        weights.append(w)
    return blocks


# --------------------------------------------------------------- plot data ---
def _axis(contigs: list[Contig]) -> dict:
    off = offsets(contigs)
    return {"contigs": [[c.name, off[c.name], c.length] for c in contigs], "total": sum(c.length for c in contigs)}


def dotplot_data(segments: list[Segment], query_contigs: list[Contig], reference_contigs: list[Contig]) -> dict:
    """Reference on x, query on y. Each segment is ``[x1, y1, x2, y2, strand, identity]`` (a line from
    (x1, y1) to (x2, y2); reverse-strand segments run downwards)."""
    r_off = offsets(reference_contigs)
    q_contigs = order_contigs(query_contigs, segments, r_off)
    q_off = offsets(q_contigs)
    lines = []
    for s in segments:
        if s.r_contig not in r_off or s.q_contig not in q_off:
            continue
        x1, x2 = r_off[s.r_contig] + s.r_start, r_off[s.r_contig] + s.r_end
        y1, y2 = q_off[s.q_contig] + s.q_start, q_off[s.q_contig] + s.q_end
        if s.strand == "-":
            y1, y2 = y2, y1
        lines.append([x1, y1, x2, y2, s.strand, round(s.identity, 2)])
    return {"x": _axis(reference_contigs), "y": _axis(q_contigs), "segments": lines}


def profile_bin_size(total: int) -> int:
    return max(1000, math.ceil(total / PROFILE_BINS / 1000) * 1000)


def profile_track(segments: list[Segment], reference_contigs: list[Contig], bin_size: int) -> list[list]:
    """Per reference bin: ``[start, end, identity or None, covered fraction]`` (concatenated coordinates).

    Identity is the aligned-length-weighted mean over the bin; bins never span two contigs.
    """
    r_off = offsets(reference_contigs)
    bins: list[list] = []
    index: dict[str, int] = {}
    for c in reference_contigs:
        index[c.name] = len(bins)
        for start in range(0, c.length, bin_size):
            bins.append([r_off[c.name] + start, r_off[c.name] + min(start + bin_size, c.length), 0.0, 0.0])
    for s in segments:
        if s.r_contig not in index:
            continue
        a, b = s.r_start - 1, s.r_end  # 0-based half-open within the contig
        for k in range(a // bin_size, (b - 1) // bin_size + 1):
            lo, hi = max(a, k * bin_size), min(b, (k + 1) * bin_size)
            if hi > lo:
                cell = bins[index[s.r_contig] + k]
                cell[2] += (hi - lo) * s.identity
                cell[3] += hi - lo
    out = []
    for start, end, ident_sum, covered in bins:
        out.append([start, end, round(ident_sum / covered, 2) if covered else None,
                    round(min(1.0, covered / (end - start)), 3)])  # fmt: skip
    return out


def profile_data(reference: str, reference_contigs: list[Contig], tracks: dict[str, list[Segment]]) -> dict:
    """Identity of every other genome along the reference (segments: query = other genome, reference).

    Tracks are sorted by aligned fraction of the reference (most similar first).
    """
    axis = _axis(reference_contigs)
    size = profile_bin_size(axis["total"])
    rows = []
    for name, segs in tracks.items():
        bins = profile_track(segs, reference_contigs, size)
        covered = sum((b[1] - b[0]) * b[3] for b in bins)
        idsum = sum((b[1] - b[0]) * b[3] * b[2] for b in bins if b[2] is not None)
        rows.append({"name": name, "bins": bins, "aligned": round(100.0 * covered / max(1, axis["total"]), 2),
                     "identity": round(idsum / covered, 2) if covered else None})  # fmt: skip
    rows.sort(key=lambda r: (-r["aligned"], r["name"]))
    return {"reference": reference, "x": axis, "bin": size, "tracks": rows}


def linear_data(
    tracks: list[str],
    contigs: dict[str, list[Contig]],
    links: dict[tuple[str, str], list[Segment]],
    max_gap: int,
) -> dict:
    """Genomes stacked top to bottom in ``tracks`` order with blocks between neighbours.

    ``links[(lower, upper)]`` holds segments with query = lower genome, reference = upper genome.
    Each block is ``[upper_start, upper_end, lower_start, lower_end, strand, identity]``
    (concatenated coordinates).
    """
    genomes, ordered, out_links = [], {}, []
    for i, name in enumerate(tracks):
        cs = contigs[name]
        if i > 0:
            upper = tracks[i - 1]
            cs = order_contigs(cs, links[(name, upper)], offsets(ordered[upper]))
        ordered[name] = cs
        genomes.append({"name": name, **_axis(cs)})
    for i in range(1, len(tracks)):
        upper, lower = tracks[i - 1], tracks[i]
        u_off, l_off = offsets(ordered[upper]), offsets(ordered[lower])
        blocks = []
        for b in merge_blocks(links[(lower, upper)], max_gap):
            if b.r_contig in u_off and b.q_contig in l_off:
                blocks.append([u_off[b.r_contig] + b.r_start, u_off[b.r_contig] + b.r_end,
                               l_off[b.q_contig] + b.q_start, l_off[b.q_contig] + b.q_end,
                               b.strand, round(b.identity, 2)])  # fmt: skip
        out_links.append({"upper": i - 1, "blocks": blocks})
    return {"genomes": genomes, "links": out_links}


# ---------------------------------------------------------------- planning ---
@dataclass(frozen=True)
class SyntenyPlan:
    enabled: bool
    reference: str | None
    dotplots: tuple[tuple[str, str], ...]  # (query, reference)
    profiles: tuple[str, ...]  # reference genomes
    note: str


def synteny_plan(
    names: list[str], policy: str = "auto", reference: str | None = None, max_genomes: int = SYNTENY_MAX_GENOMES
) -> SyntenyPlan:
    """Which pairwise plots to make.

    * ``never``: none.
    * with a reference: every other genome against it (dot plots, one identity profile) and the
      linear plot of the reference and its ``max_genomes - 1`` closest genomes;
    * ``always``, or ``auto`` with at most ``max_genomes`` genomes: every pair (the alphabetically
      first genome is the reference), every genome's identity profile and the linear plot of all genomes;
    * otherwise none (only the summary plots).
    """
    if policy not in PLOT_POLICIES:
        raise ValueError(f"synteny policy must be one of {PLOT_POLICIES}, got {policy!r}")
    names = sorted(names)
    if reference is not None and reference not in names:
        raise ValueError(f"reference genome {reference!r} is not among the input genomes")
    if policy == "never":
        return SyntenyPlan(False, None, (), (), "disabled")
    if reference is not None:
        pairs = tuple((q, reference) for q in names if q != reference)
        return SyntenyPlan(True, reference, pairs, (reference,), f"{len(pairs)} genomes against {reference}")
    if policy == "always" or len(names) <= max_genomes:
        pairs = tuple((b, a) for i, a in enumerate(names) for b in names[i + 1 :])
        return SyntenyPlan(True, None, pairs, tuple(names), f"all {len(pairs)} pairs")
    return SyntenyPlan(False, None, (), (), f"skipped: more than {max_genomes} genomes (choose a reference genome)")


def module_plan(
    mode: str, input_type: str, genomes: dict[str, str | Path], policy: str = "auto", reference: str | None = None
) -> SyntenyPlan:
    """:func:`synteny_plan` for a module run; gene-based plots (AAI/POCP) need gene coordinates, which
    protein input only has with Prodigal-style headers."""
    if mode in ("aai", "pocp") and input_type == "protein" and policy != "never":
        if reference is not None and reference not in genomes:
            raise ValueError(f"reference genome {reference!r} is not among the input genomes")
        lacking = [n for n, p in sorted(genomes.items()) if not has_gene_coordinates(p)]
        if lacking:
            note = f"skipped: no gene coordinates in protein headers ({', '.join(lacking[:3])}{' ...' if len(lacking) > 3 else ''})"
            return SyntenyPlan(False, None, (), (), note)
    plan = synteny_plan(list(genomes), policy, reference)
    if mode != "ani":  # identity profiles are only made from nucleotide alignments
        plan = SyntenyPlan(plan.enabled, plan.reference, plan.dotplots, (), plan.note)
    return plan


def plot_outputs(metric: str, plan: SyntenyPlan) -> list[str]:
    """Pairwise plot files of a plan (relative to the output directory)."""
    if not plan.enabled:
        return []
    d = f"plots/{metric}"
    out = [f"{d}/linear.{x}" for x in ("pdf", "png")]
    out += [f"{d}/dotplot/{q}_vs_{r}.{x}" for q, r in plan.dotplots for x in ("pdf", "png")]
    out += [f"{d}/profile/{r}.{x}" for r in plan.profiles for x in ("pdf", "png")]
    return out


def linear_tracks(
    names: list[str], values: np.ndarray, reference: str | None = None, max_tracks: int = SYNTENY_MAX_GENOMES
) -> list[str]:
    """Genomes of the linear plot, in UPGMA order of the similarity matrix ``values`` (rows/cols = ``names``).

    Without a reference all genomes are used; with one, the reference and its ``max_tracks - 1``
    most similar genomes.
    """
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.spatial.distance import squareform

    from genodist.core.tree import symmetrize, to_distance

    dist, _ = to_distance(symmetrize(np.asarray(values, dtype=float)))
    idx = list(range(len(names)))
    if reference is not None:
        r = names.index(reference)
        idx = sorted(idx, key=lambda j: (j != r, dist[r, j], names[j]))[:max_tracks]
        idx.sort()
    if len(idx) <= 2:
        return [names[i] for i in idx]
    sub = dist[np.ix_(idx, idx)]
    return [names[idx[int(k)]] for k in leaves_list(linkage(squareform(sub, checks=False), method="average"))]


# ------------------------------------------------------------- summaries ---
# Similarity thresholds for the cluster tables: ANI 95 % (species), POCP 50 % (genus)
CLUSTER_THRESHOLDS = {"ANI": 95.0, "POCP": 50.0}


def threshold_clusters(names: list[str], values: np.ndarray, threshold: float) -> list[int]:
    """Clusters of genomes whose average-linkage (UPGMA) similarity is >= ``threshold``.

    Same symmetrised distance as the UPGMA tree, cut at ``100 - threshold`` (as dRep's secondary
    clustering). Clusters are numbered from 1 by decreasing size, then by first genome name.
    """
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    from genodist.core.tree import symmetrize, to_distance

    if len(names) == 1:
        return [1]
    dist, _ = to_distance(symmetrize(np.asarray(values, dtype=float)))
    raw = fcluster(linkage(squareform(dist, checks=False), method="average"), t=100.0 - threshold, criterion="distance")
    members: dict[int, list[str]] = {}
    for name, c in zip(names, raw):
        members.setdefault(int(c), []).append(name)
    ranked = sorted(members, key=lambda c: (-len(members[c]), min(members[c])))
    renumber = {c: i for i, c in enumerate(ranked, 1)}
    return [renumber[int(c)] for c in raw]


def write_clusters(path: str | Path, names: list[str], clusters: list[int], metric: str, threshold: float) -> None:
    size = {c: clusters.count(c) for c in clusters}
    with open(path, "w") as fh:
        fh.write(f"# genomes with average-linkage {metric} >= {threshold:g}%\n")
        fh.write("genome\tcluster\tcluster_size\n")
        for name, c in sorted(zip(names, clusters), key=lambda x: (x[1], x[0])):
            fh.write(f"{name}\t{c}\t{size[c]}\n")


def _results(table: str | Path) -> list[dict[str, str]]:
    with open(table) as fh:
        header = next(fh).rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]


# Per-genome coverage behind each metric, as in <METRIC>_results.tsv: (column of genome1, of genome2, wording).
# ANI counts aligned bases; AAI and POCP count proteins.
COVERAGE = {
    "ANI": ("AF1", "AF2", "aligned"),
    "AAI": ("OF1", "OF2", "proteins with an ortholog"),
    "POCP": ("conserved_frac1", "conserved_frac2", "proteins conserved"),
}


def pair_coverage(metric: str, table: str | Path) -> dict[tuple[str, str], tuple[float | None, float | None]]:
    """``{(genome1, genome2): (% of genome1, % of genome2)}`` for every row of the results table
    (None where NA). For ANI the two values come from the two directions of ANIb/skani."""
    c1, c2, _ = COVERAGE[metric]
    return {(r["genome1"], r["genome2"]): tuple(None if r[c] == "NA" else float(r[c]) for c in (c1, c2))
            for r in _results(table)}  # fmt: skip


def coverage_text(metric: str, query: str, reference: str, coverage) -> str:
    """One line for a plot of ``query`` against ``reference``: ``aligned: 62.3% of A, 58.1% of B``.

    ``coverage`` is (% of query, % of reference), or None when the pair has no row."""
    pct = ["NA" if v is None else f"{v:.1f}%" for v in (coverage or (None, None))]
    return f"{COVERAGE[metric][2]}: {pct[0]} of {query}, {pct[1]} of {reference}"


def scatter_points(metric: str, table: str | Path) -> dict:
    """Points of the summary scatter plot from ``<METRIC>_results.tsv``.

    * ANI: AF (x) vs ANI (y), every ordered pair; guides at 95 % ANI and 60 % AF (species);
    * AAI: orthologous fraction (x) vs AAI (y), every unordered pair;
    * POCP: proteome size ratio (smaller / larger, x) vs POCP (y), every unordered pair; guide at
      50 % POCP (genus). POCP tends to be lower for proteomes of very different size.
    """
    rows = _results(table)
    points = []
    if metric == "ANI":
        for r in rows:
            if r["ANI"] != "NA":
                points.append({"x": float(r["AF"]), "y": float(r["ANI"]), "label": f"{r['genome1']} vs {r['genome2']}"})
        return {"x_label": "alignment fraction of genome1 (%)", "y_label": "ANI (%)", "points": points,
                "x_guide": 60.0, "y_guide": 95.0, "directed": True}  # fmt: skip
    for r in rows:
        if r["genome1"] >= r["genome2"] or r[metric] == "NA":
            continue
        label = f"{r['genome1']} vs {r['genome2']}"
        if metric == "AAI":
            points.append({"x": float(r["OF"]), "y": float(r["AAI"]), "label": label})
        elif metric == "POCP":
            p1, p2 = int(r["proteins1"]), int(r["proteins2"])
            points.append({"x": 100.0 * min(p1, p2) / max(p1, p2, 1), "y": float(r["POCP"]), "label": label})
        else:
            raise ValueError(f"no scatter plot for {metric}")
    if metric == "AAI":
        return {"x_label": "orthologous fraction (%)", "y_label": "AAI (%)", "points": points,
                "x_guide": None, "y_guide": None, "directed": False}  # fmt: skip
    return {"x_label": "proteome size ratio, smaller / larger (%)", "y_label": "POCP (%)", "points": points,
            "x_guide": None, "y_guide": 50.0, "directed": False}  # fmt: skip


def summary_outputs(metric: str) -> list[str]:
    """Extra summary files of the ANI/AAI/POCP modules (made for any number of genomes)."""
    out = [f"{metric}_scatter.pdf", f"{metric}_scatter.png"]
    if metric in CLUSTER_THRESHOLDS:
        out.insert(0, f"{metric}_clusters.tsv")
    return out
