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

from genodist.core.aai import AaiResult, aai_pair, write_aai_tables
from genodist.core.ani import ANIB_BLASTN_ARGS, ANIB_BLASTN_OUTFMT, ANIB_FRAGMENT_LENGTH, AniResult
from genodist.core.ani import parse_anib_blast, write_ani_tables
from genodist.core.fasta import count_sequences, fasta_length, fragment_genome, prepare_proteins, read_fasta
from genodist.core.pocp import PocpResult, pocp_pair, write_pocp_tables
from genodist.core.tree import nj_newick, read_matrix, symmetrize, to_distance, upgma_newick, write_distance_matrix

TMP = Path(tempfile.mkdtemp(prefix="genodist_"))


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


def fragments(genome: str) -> str:
    """ANIb query fragments (1020 nt, tails kept) and the genome length."""
    g, f = _write("g.fna", genome), TMP / "frag.fna"
    n = fragment_genome(g, f, ANIB_FRAGMENT_LENGTH)
    return json.dumps({"fasta": f.read_text(), "n": n, "length": fasta_length(g)})


def predict_proteins(genome: str) -> str:
    """Prodigal gene prediction (pyrodigal; single-genome mode, metagenomic mode below 20 kb)."""
    import pyrodigal

    seqs = [s.upper() for _, s in read_fasta(_write("g.fna", genome))]
    total = sum(len(s) for s in seqs)
    finder = pyrodigal.GeneFinder(meta=total < 20000)
    if total >= 20000:
        finder.train(*[s.encode() for s in seqs])
    out = []
    for seq in seqs:
        for gene in finder.find_genes(seq.encode()):
            out.append(f">g\n{gene.translate()}\n")
    raw = _write("raw.faa", "".join(out))
    return clean_proteins(raw.read_text())


def clean_proteins(faa: str) -> str:
    """genodist.core.fasta.prepare_proteins: short unique IDs p1..pN, no terminal '*'."""
    src, dst = _write("in.faa", faa), TMP / "prepared.faa"
    if prepare_proteins(src, dst) == 0:
        raise ValueError("no protein sequences")
    return dst.read_text()


# --------------------------------------------------------- pair results ---
def ani_pair(query: str, reference: str, blast_tsv: str, query_length: int) -> str:
    ani, af, n = parse_anib_blast(_write("anib.tsv", blast_tsv), query_length)
    return json.dumps({"query": query, "reference": reference, "ani": None if math.isnan(ani) else ani, "af": af})


def protein_pair(g1: str, g2: str, hits12: str, hits21: str, n1: int, n2: int, aai_opts: str, pocp_opts: str) -> str:
    """AAI (CompareM-style RBH) and POCP (Qin et al. 2014 / POCP-nf) from the same searches."""
    h12, h21 = _write("h12.tsv", hits12), _write("h21.tsv", hits21)
    a, p = json.loads(aai_opts), json.loads(pocp_opts)
    r = aai_pair(g1, g2, h12, h21, n1, n2, a["min_identity"], a["min_coverage"], a["max_evalue"])
    q = pocp_pair(g1, g2, h12, h21, n1, n2, p["max_evalue"], p["min_identity"], p["min_coverage"])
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
    dist, n_missing = to_distance(symmetrize(values))
    distance = TMP / f"{metric}_distance.tsv"
    write_distance_matrix(dist, mnames, distance)
    order = list(range(len(mnames)))
    if len(mnames) > 2:  # same UPGMA ordering as the command-line heatmap
        order = [int(i) for i in leaves_list(linkage(squareform(dist, checks=False), method="average"))]
    return json.dumps({
        "names": mnames,
        "values": [[None if math.isnan(v) else float(v) for v in row] for row in values],
        "order": order,
        "missing": n_missing,
        "files": {
            f"{metric}_results.tsv": table.read_text(),
            f"{metric}_matrix.tsv": matrix.read_text(),
            f"{metric}_distance.tsv": distance.read_text(),
            f"{metric}_UPGMA.nwk": upgma_newick(dist, mnames) + "\n",
            f"{metric}_NJ.nwk": nj_newick(dist, mnames) + "\n",
        },
    })  # fmt: skip


__all__ = ["np"]
