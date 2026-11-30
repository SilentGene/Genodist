#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Generate the tiny deterministic genomes in tests/data/synthetic/ (committed to the repo).

Three ~36 kb "genomes" built from 45 forward-strand ORFs (sharing homologous spacers) so that Prodigal finds real genes:
  synA  - random reference
  synB  - synA with ~2% of codons replaced     (same "species")
  synC  - synA with ~25% of codons replaced, 8 genes lost, 6 new genes (distant)
Proteins (*.faa) are the exact translations of the ORFs.
Re-running this script reproduces the files byte-for-byte.
"""

import random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "synthetic"
BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES if a + b + c not in STOPS]
CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TGT": "C", "TGC": "C",
    "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R",
    "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
RBS_SPACER = "AGGAGGTAAACA"  # Shine-Dalgarno + spacer before each start codon


def random_gene(rng: random.Random, n_codons: int) -> list[str]:
    return ["ATG"] + [rng.choice(CODONS) for _ in range(n_codons)] + ["TAA"]


def mutate(rng: random.Random, gene: list[str], rate: float) -> list[str]:
    body = [rng.choice(CODONS) if rng.random() < rate else c for c in gene[1:-1]]
    return [gene[0]] + body + [gene[-1]]


def intergenic(rng: random.Random) -> str:
    """AT-rich spacer between genes."""
    return "".join(rng.choice("AATTAATTGC") for _ in range(rng.randint(60, 140)))


def mutate_dna(rng: random.Random, seq: str, rate: float) -> str:
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in seq)


def build(genes: list[list[str]], spacers: list[str]) -> str:
    """Interleave spacers and genes: spacer0 RBS gene1 spacer1 RBS gene2 ..."""
    parts = [spacers[0]]
    for g, sp in zip(genes, spacers[1:]):
        parts += [RBS_SPACER, "".join(g), sp]
    return "".join(parts)


def wrap(seq: str, width: int = 70) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def write(name: str, dna: str, genes: list[list[str]]) -> None:
    (OUT / "genomes" / f"{name}.fna").write_text(f">{name}_contig1\n{wrap(dna)}\n")
    with open(OUT / "proteins" / f"{name}.faa", "w") as fh:
        for i, g in enumerate(genes, 1):
            prot = "".join(CODE[c] for c in g[:-1])
            fh.write(f">{name}_prot{i}\n{wrap(prot)}\n")


def main() -> None:
    rng = random.Random(20251130)
    for sub in ("genomes", "proteins"):
        (OUT / sub).mkdir(parents=True, exist_ok=True)
    genes_a = [random_gene(rng, rng.randint(200, 300)) for _ in range(45)]
    spacers_a = [intergenic(rng) for _ in range(46)]
    # synB: same species (~1.5% nt divergence)
    genes_b = [mutate(rng, g, 0.02) for g in genes_a]
    spacers_b = [mutate_dna(rng, sp, 0.03) for sp in spacers_a]
    # synC: distant; loses every 6th gene, gains 6 unrelated genes
    keep = [i for i in range(45) if i % 6 != 5]
    genes_c = [mutate(rng, genes_a[i], 0.25) for i in keep] + [random_gene(rng, 250) for _ in range(6)]
    spacers_c = [mutate_dna(rng, sp, 0.25) for sp in spacers_a[: len(genes_c) + 1]]
    for name, genes, spacers in (
        ("synA", genes_a, spacers_a),
        ("synB", genes_b, spacers_b),
        ("synC", genes_c, spacers_c),
    ):
        write(name, build(genes, spacers), genes)


if __name__ == "__main__":
    main()
