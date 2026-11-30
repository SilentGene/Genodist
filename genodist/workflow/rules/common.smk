# SPDX-License-Identifier: AGPL-3.0-or-later
import re

MODES = ("ani", "aai", "pocp", "16s", "markers", "pangenome")
MODE = config.get("mode")
if MODE not in MODES:
    raise ValueError(f"config['mode'] must be one of {MODES}, got {MODE!r}")

INPUT_TYPE = config.get("input_type", "dna")
if INPUT_TYPE not in ("dna", "protein"):
    raise ValueError(f"config['input_type'] must be 'dna' or 'protein', got {INPUT_TYPE!r}")

# genome name -> absolute path of its input FASTA (DNA or protein, see INPUT_TYPE)
GENOMES = dict(config["genomes"])
NAMES = sorted(GENOMES)
if len(NAMES) < 2:
    raise ValueError("At least 2 genomes are required")

# Ordered pairs (both directions) of distinct genomes
PAIRS = [(a, b) for a in NAMES for b in NAMES if a != b]
PAIR_G1 = [a for a, _ in PAIRS]
PAIR_G2 = [b for _, b in PAIRS]
# Unordered pairs (genome1 < genome2) for symmetric measures
UPAIR_G1 = [a for a, b in PAIRS if a < b]
UPAIR_G2 = [b for a, b in PAIRS if a < b]

# Restrict wildcards to the real genome names, so "<g1>_vs_<g2>" is never ambiguous
_name_re = "|".join(re.escape(n) for n in NAMES)


wildcard_constraints:
    genome=_name_re,
    genome1=_name_re,
    genome2=_name_re,


def input_fasta(wildcards):
    return GENOMES[wildcards.genome]
