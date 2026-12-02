# SPDX-License-Identifier: AGPL-3.0-or-later
"""Thin layer between the web page and genodist.core (runs inside Pyodide).

All inputs and outputs are strings / plain values so they cross the JavaScript boundary easily;
the computations are the unchanged genodist.core functions used by the command-line tool.
"""

import json
import math
import tempfile
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from genodist.core.aai import AAI_MIN_COVERAGE, AAI_MIN_IDENTITY, AaiResult, aai_pair, best_hits, reciprocal_best_hits
from genodist.core.aai import write_aai_tables
from genodist.core.ani import ANIB_BLASTN_ARGS, ANIB_BLASTN_OUTFMT, ANIB_FRAGMENT_LENGTH, AniResult
from genodist.core.ani import parse_anib_blast, write_ani_tables
from genodist.core.fasta import count_sequences, fasta_length, fragment_genome, prepare_proteins, read_fasta
from genodist.core.pocp import PocpResult, pocp_pair, write_pocp_tables
from genodist.core.synteny import (
    ANI_BLOCK_GAP,
    CLUSTER_THRESHOLDS,
    COVERAGE,
    GENE_BLOCK_GAP,
    SYNTENY_MAX_GENOMES,
    Contig,
    Gene,
    anib_segments,
    coverage_text,
    dotplot_data,
    gene_contigs,
    linear_data,
    linear_tracks,
    pair_coverage,
    prodigal_genes,
    profile_data,
    rbh_segments,
    read_contigs,
    scatter_points,
    threshold_clusters,
    write_clusters,
)
from genodist.core.tree import nj_newick, read_matrix, symmetrize, to_distance, upgma_newick, write_distance_matrix

TMP = Path(tempfile.mkdtemp(prefix="genodist_"))

# Kept in the worker between calls, so plot data can be made on demand without re-sending sequences:
#   contigs[genome], genes[genome], segments[kind][(query, reference)], matrix[metric] = (names, values),
#   coverage[metric][(genome1, genome2)] = (% of genome1, % of genome2)
# kind is "ANI" (ANIb fragments) or "genes" (reciprocal best hits, shared by AAI and POCP).
STORE: dict = {"contigs": {}, "genes": {}, "segments": {"ANI": {}, "genes": {}}, "matrix": {}, "coverage": {}}


def reset() -> None:
    """Forget the results of the previous run (genome contigs are kept)."""
    STORE["genes"].clear()
    STORE["matrix"].clear()
    STORE["coverage"].clear()
    for kind in STORE["segments"].values():
        kind.clear()


def _write(name: str, text: str) -> Path:
    path = TMP / name
    path.write_text(text)
    return path


def settings() -> str:
    """Search settings shared with the command-line tool."""
    return json.dumps({
        "anib_blastn_args": ANIB_BLASTN_ARGS.split(),
        "anib_outfmt": ANIB_BLASTN_OUTFMT,
        "fragment_length": ANIB_FRAGMENT_LENGTH,
        "search_outfmt": "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen",
    })


# --------------------------------------------------------------- inputs ---
def inspect_fasta(text: str) -> str:
    """Number of sequences, total length and a guess of the alphabet."""
    path = _write("inspect.fa", text)
    records = list(read_fasta(path))
    if not records:
        raise ValueError("no FASTA records found")
    sample = "".join(s for _, s in records)[:20000].upper()
    dna = sum(sample.count(c) for c in "ACGTN") / max(1, len(sample)) > 0.9
    return json.dumps({"sequences": len(records), "length": sum(len(s) for _, s in records),
                       "type": "dna" if dna else "protein"})  # fmt: skip


def register_genome(name: str, genome: str) -> None:
    """Remember the contigs of a genome (for the comparison plots)."""
    STORE["contigs"][name] = read_contigs(_write("g.fna", genome))


def fragments(genome: str) -> str:
    """ANIb query fragments (1020 nt, tails kept) and the genome length."""
    g, f = _write("g.fna", genome), TMP / "frag.fna"
    n = fragment_genome(g, f, ANIB_FRAGMENT_LENGTH)
    return json.dumps({"fasta": f.read_text(), "n": n, "length": fasta_length(g)})


def predict_proteins(name: str, genome: str) -> str:
    """Prodigal gene prediction (pyrodigal; single-genome mode, metagenomic mode below 20 kb).

    Headers are written as Prodigal writes them (``>contig_N # start # end # strand # ...``), so the
    gene coordinates are read exactly as in the command-line tool.
    """
    import pyrodigal

    records = [(h.split()[0], s.upper()) for h, s in read_fasta(_write("g.fna", genome))]
    total = sum(len(s) for _, s in records)
    finder = pyrodigal.GeneFinder(meta=total < 20000)
    if total >= 20000:
        finder.train(*[s.encode() for _, s in records])
    out = []
    for contig, seq in records:
        for i, gene in enumerate(finder.find_genes(seq.encode()), 1):
            out.append(f">{contig}_{i} # {gene.begin} # {gene.end} # {gene.strand} # ID=\n{gene.translate()}\n")
    return clean_proteins(name, "".join(out))


def clean_proteins(name: str, faa: str) -> str:
    """genodist.core.fasta.prepare_proteins (short unique IDs p1..pN, no terminal '*'), plus whether
    the headers carry Prodigal-style gene coordinates (needed for the gene-order plots)."""
    src, dst = _write("in.faa", faa), TMP / "prepared.faa"
    if prepare_proteins(src, dst) == 0:
        raise ValueError("no protein sequences")
    genes = prodigal_genes(src)
    if genes is None:
        STORE["genes"].pop(name, None)
    else:
        STORE["genes"][name] = {f"p{i}": g for i, g in enumerate(genes, 1)}
        if name not in STORE["contigs"]:
            STORE["contigs"][name] = gene_contigs(genes)
    return json.dumps({"faa": dst.read_text(), "coordinates": genes is not None})


# --------------------------------------------------------- pair results ---
def ani_pair(query: str, reference: str, blast_tsv: str, query_length: int) -> str:
    path = _write("anib.tsv", blast_tsv)
    ani, af, n = parse_anib_blast(path, query_length)
    if query in STORE["contigs"] and reference in STORE["contigs"]:
        segs = anib_segments(path, STORE["contigs"][query], STORE["contigs"][reference])
        STORE["segments"]["ANI"][(query, reference)] = segs
    return json.dumps({"query": query, "reference": reference, "ani": None if math.isnan(ani) else ani, "af": af})


def protein_pair(g1: str, g2: str, hits12: str, hits21: str, n1: int, n2: int, aai_opts: str, pocp_opts: str) -> str:
    """AAI (CompareM-style RBH) and POCP (Qin et al. 2014 / POCP-nf) from the same searches."""
    h12, h21 = _write("h12.tsv", hits12), _write("h21.tsv", hits21)
    a, p = json.loads(aai_opts), json.loads(pocp_opts)
    r = aai_pair(g1, g2, h12, h21, n1, n2, a["min_identity"], a["min_coverage"], a["max_evalue"])
    q = pocp_pair(g1, g2, h12, h21, n1, n2, p["max_evalue"], p["min_identity"], p["min_coverage"])
    genes = STORE["genes"]
    if g1 in genes and g2 in genes:  # orthologs (AAI rules) at their gene positions; query = g2, as in the CLI
        # same orientation as aai_pair, so that tied bitscores give the same orthologs as the AAI value
        rbh = reciprocal_best_hits(best_hits(h12, a["min_identity"], a["min_coverage"], a["max_evalue"]),
                                   best_hits(h21, a["min_identity"], a["min_coverage"], a["max_evalue"]))  # fmt: skip
        rbh = [(p2, p1, identity) for p1, p2, identity in rbh]
        STORE["segments"]["genes"][(g2, g1)] = rbh_segments(rbh, genes[g2], genes[g1])
    nan = lambda x: None if math.isnan(x) else x  # noqa: E731
    return json.dumps({
        "aai": {"genome1": g1, "genome2": g2, "aai": nan(r.aai), "sd": r.sd, "orthologs": r.orthologs,
                "proteins1": n1, "proteins2": n2, "of": r.of},
        "pocp": {"genome1": g1, "genome2": g2, "pocp": nan(q.pocp), "conserved1": q.conserved1,
                 "conserved2": q.conserved2, "proteins1": n1, "proteins2": n2},
    })  # fmt: skip


def count_proteins(faa: str) -> int:
    return count_sequences(_write("count.faa", faa))


# ------------------------------------------------------------- reports ---
def _num(x):
    return math.nan if x is None else float(x)


def report(metric: str, names_json: str, pairs_json: str) -> str:
    """Result files (same formats as the command-line tool) and the UPGMA order for the heatmap."""
    names, pairs = json.loads(names_json), json.loads(pairs_json)
    table, matrix = TMP / f"{metric}_results.tsv", TMP / f"{metric}_matrix.tsv"
    if metric == "ANI":
        results = [AniResult(p["query"], p["reference"], _num(p["ani"]), _num(p["af"])) for p in pairs]
        write_ani_tables(results, names, table, matrix)
    elif metric == "AAI":
        results = [AaiResult(p["genome1"], p["genome2"], _num(p["aai"]), p["sd"], p["orthologs"], p["proteins1"],
                             p["proteins2"], p["of"]) for p in pairs]  # fmt: skip
        write_aai_tables(results, names, table, matrix)
    elif metric == "POCP":
        results = [PocpResult(p["genome1"], p["genome2"], _num(p["pocp"]), p["conserved1"], p["conserved2"],
                              p["proteins1"], p["proteins2"]) for p in pairs]  # fmt: skip
        write_pocp_tables(results, names, table, matrix)
    else:
        raise ValueError(f"unknown metric {metric}")
    mnames, values = read_matrix(matrix)
    STORE["matrix"][metric] = (mnames, values)
    cov = STORE["coverage"][metric] = pair_coverage(metric, table)
    dist, n_missing = to_distance(symmetrize(values))
    distance = TMP / f"{metric}_distance.tsv"
    write_distance_matrix(dist, mnames, distance)
    extra = {}
    if metric in CLUSTER_THRESHOLDS:
        clusters = TMP / f"{metric}_clusters.tsv"
        t = CLUSTER_THRESHOLDS[metric]
        write_clusters(clusters, mnames, threshold_clusters(mnames, values, t), metric, t)
        extra[f"{metric}_clusters.tsv"] = clusters.read_text()
    order = list(range(len(mnames)))
    if len(mnames) > 2:  # same UPGMA ordering as the command-line heatmap
        order = [int(i) for i in leaves_list(linkage(squareform(dist, checks=False), method="average"))]
    return json.dumps({
        "names": mnames,
        "values": [[None if math.isnan(v) else float(v) for v in row] for row in values],
        "order": order,
        "missing": n_missing,
        # coverage[i][j] = [% of names[i], % of names[j]] for the pair (row i, column j); null if none
        "coverage": [[list(cov[(a, b)]) if (a, b) in cov else None for b in mnames] for a in mnames],
        "coverage_label": COVERAGE[metric][2],
        "scatter": scatter_points(metric, table),
        "files": {
            f"{metric}_results.tsv": table.read_text(),
            f"{metric}_matrix.tsv": matrix.read_text(),
            f"{metric}_distance.tsv": distance.read_text(),
            f"{metric}_UPGMA.nwk": upgma_newick(dist, mnames) + "\n",
            f"{metric}_NJ.nwk": nj_newick(dist, mnames) + "\n",
            **extra,
        },
    })  # fmt: skip


# ---------------------------------------------------- comparison plots ---
def _segments(kind: str, query: str, reference: str):
    store = STORE["segments"][kind]
    if (query, reference) in store:
        return store[(query, reference)]
    if (reference, query) in store:
        return [s.swapped() for s in store[(reference, query)]]
    raise ValueError(f"no alignments between {query} and {reference}")


def synteny_available(kind: str) -> str:
    """Genomes that have alignments of this kind ("ANI" or "genes"), sorted."""
    names = {g for pair in STORE["segments"][kind] for g in pair}
    return json.dumps(sorted(names))


def dotplot(kind: str, query: str, reference: str, metric: str) -> str:
    """Dot plot data, plus the coverage of both genomes as used for ``metric`` (``coverage`` line)."""
    contigs = STORE["contigs"]
    data = dotplot_data(_segments(kind, query, reference), contigs[query], contigs[reference])
    cov = STORE["coverage"].get(metric, {}).get((query, reference))
    data["coverage"] = coverage_text(metric, query, reference, cov)
    return json.dumps(data)


def profile(reference: str) -> str:
    """Identity of every other genome along ``reference`` (ANIb fragments of the other genome)."""
    others = sorted({q for q, r in STORE["segments"]["ANI"] if r == reference})
    tracks = {q: STORE["segments"]["ANI"][(q, reference)] for q in others}
    return json.dumps(profile_data(reference, STORE["contigs"][reference], tracks))


def linear(kind: str, metric: str, reference: str | None = None) -> str:
    """Linear synteny data: all genomes (up to SYNTENY_MAX_GENOMES), otherwise ``reference`` and its
    closest genomes, in UPGMA order of the metric's matrix (as in the command-line tool)."""
    names, values = STORE["matrix"][metric]
    if len(names) > SYNTENY_MAX_GENOMES and not reference:
        reference = names[0]
    tracks = linear_tracks(names, values, reference or None)
    links = {(tracks[i + 1], tracks[i]): _segments(kind, tracks[i + 1], tracks[i]) for i in range(len(tracks) - 1)}
    gap = ANI_BLOCK_GAP if kind == "ANI" else GENE_BLOCK_GAP
    return json.dumps(linear_data(tracks, {t: STORE["contigs"][t] for t in tracks}, links, gap))


__all__ = ["np", "Contig", "Gene"]
