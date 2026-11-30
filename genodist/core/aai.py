# SPDX-License-Identifier: AGPL-3.0-or-later
"""AAI from reciprocal blastp tabular output.

NOTE (PLAN R5/R6, phase 3): algorithm ported unchanged from the original scripts/utils.py.
"""


def parse_blastp_output(blast_output, min_identity=30, min_coverage=70):
    """Hits passing identity and (query and subject) coverage thresholds.

    Input format: ``-outfmt "6 qseqid sseqid pident length qlen slen"``.
    """
    hits = []
    with open(blast_output) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            qseqid, sseqid = parts[0], parts[1]
            pident = float(parts[2])
            align_length, qlen, slen = int(parts[3]), int(parts[4]), int(parts[5])
            q_coverage = align_length / qlen * 100
            s_coverage = align_length / slen * 100
            if q_coverage >= min_coverage and s_coverage >= min_coverage and pident >= min_identity:
                hits.append(
                    {"query": qseqid, "subject": sseqid, "identity": pident, "alignment_length": align_length}
                )
    return hits


def find_bbh(bbh1, bbh2):
    best_hits1 = {a["query"]: a for a in bbh1}
    best_hits2 = {a["query"]: a for a in bbh2}
    return [
        hit
        for query, hit in best_hits1.items()
        if hit["subject"] in best_hits2 and best_hits2[hit["subject"]]["subject"] == query
    ]


def calculate_aai(bbh, query_count):
    """AAI summary statistics for a list of bidirectional best hits."""
    num_hits = len(bbh)
    if num_hits == 0:
        return {"aai": 0, "std_dev": 0, "hit_count": 0, "query_count": query_count, "hit_percentage": 0}
    mean_identity = sum(h["identity"] for h in bbh) / num_hits
    variance = sum((h["identity"] - mean_identity) ** 2 for h in bbh) / num_hits
    return {
        "aai": mean_identity,
        "std_dev": variance**0.5,
        "hit_count": num_hits,
        "query_count": query_count,
        "hit_percentage": (num_hits / query_count) * 100 if query_count > 0 else 0,
    }


def aai_from_blast_pair(blast_1vs2, blast_2vs1, min_identity=30, min_coverage=70):
    """AAI of a genome pair from its two directional blastp results."""
    hits1 = parse_blastp_output(blast_1vs2, min_identity, min_coverage)
    hits2 = parse_blastp_output(blast_2vs1, min_identity, min_coverage)
    bbh = find_bbh(hits1, hits2)
    gene_count1 = len({h["query"] for h in hits1})
    gene_count2 = len({h["query"] for h in hits2})
    return calculate_aai(bbh, min(gene_count1, gene_count2))
