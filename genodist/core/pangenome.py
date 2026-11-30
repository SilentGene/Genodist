# SPDX-License-Identifier: AGPL-3.0-or-later
"""Pan-genome measures from Panaroo or OrthoFinder output.

* Gene content: Jaccard similarity of the gene families present in two genomes
  (``gene_presence_absence.Rtab``): shared / (present in either) x 100.
* Core genome: nucleotide identity over the columns of the core-gene alignment where both
  genomes have an unambiguous base (A/C/G/T), gaps and ambiguous bases skipped.
"""

import itertools
from pathlib import Path

from genodist.core.fasta import read_fasta

_ACGT = set("ACGT")


def read_rtab(path: str | Path) -> tuple[list[str], dict[str, set[str]]]:
    """Genomes and the set of gene families present in each, from Panaroo's ``.Rtab``."""
    with open(path) as fh:
        genomes = fh.readline().rstrip("\n").split("\t")[1:]
        present: dict[str, set[str]] = {g: set() for g in genomes}
        for line in fh:
            gene, *flags = line.rstrip("\n").split("\t")
            for g, flag in zip(genomes, flags):
                if flag.strip() not in ("", "0"):
                    present[g].add(gene)
    return genomes, present


def gene_content_similarity(present: dict[str, set[str]]) -> list[tuple[str, str, float, int, int, int]]:
    """``(g1, g2, jaccard %, shared, genes1, genes2)`` for all unordered pairs."""
    out = []
    for a, b in itertools.combinations(present, 2):
        shared = len(present[a] & present[b])
        union = len(present[a] | present[b])
        out.append((a, b, 100.0 * shared / union if union else float("nan"), shared, len(present[a]), len(present[b])))
    return out


def nucleotide_identity(a: str, b: str) -> tuple[float, int]:
    same = compared = 0
    for x, y in zip(a.upper(), b.upper()):
        if x in _ACGT and y in _ACGT:
            compared += 1
            same += x == y
    return (100.0 * same / compared if compared else float("nan")), compared


def core_alignment_identities(alignment_fasta: str | Path) -> list[tuple[str, str, float, int]]:
    seqs = [(h.split()[0], s) for h, s in read_fasta(alignment_fasta)]
    return [(a, b, *nucleotide_identity(sa, sb)) for (a, sa), (b, sb) in itertools.combinations(seqs, 2)]


def orthofinder_families(orthogroups_tsv: str | Path, unassigned_tsv: str | Path) -> dict[str, dict[str, int]]:
    """Gene families from OrthoFinder: {family: {genome: number of genes}}.

    Orthogroups plus unassigned genes (each one a genome-specific family of one gene), so that
    species-specific genes count towards the union in the Jaccard similarity, as Panaroo's
    singleton clusters do.
    """
    families: dict[str, dict[str, int]] = {}
    for path in (orthogroups_tsv, unassigned_tsv):
        with open(path) as fh:
            genomes = fh.readline().rstrip("\n").split("\t")[1:]
            for line in fh:
                og, *cells = line.rstrip("\n").split("\t")
                counts = {g: len([x for x in c.split(", ") if x]) for g, c in zip(genomes, cells) if c.strip()}
                if counts:
                    families[og] = counts
    return families


def write_rtab(families: dict[str, dict[str, int]], genomes: list[str], path: str | Path) -> None:
    """Presence (1) / absence (0) matrix in Panaroo's ``.Rtab`` layout (families x genomes)."""
    with open(path, "w") as fh:
        fh.write("\t".join(["Gene", *genomes]) + "\n")
        for fam, counts in families.items():
            fh.write("\t".join([fam, *("1" if counts.get(g, 0) else "0" for g in genomes)]) + "\n")

