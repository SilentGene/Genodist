# SPDX-License-Identifier: AGPL-3.0-or-later
"""Linear synteny plot of neighbouring genomes (Snakemake `script:`)."""

import sys

from genodist.core.synteny import linear_data, read_contigs_table, read_segments
from genodist.plotting import linear

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

sm = snakemake  # noqa: F821
with open(sm.input.tracks) as fh:
    tracks = [line.strip() for line in fh if line.strip()]
contigs = {t: read_contigs_table(p) for t, p in zip(tracks, sm.input.contigs)}
links = {(tracks[i + 1], tracks[i]): read_segments(p) for i, p in enumerate(sm.input.segments)}
data = linear_data(tracks, contigs, links, sm.params.max_gap)
subtitle = f"{sm.params.label}; genomes in {sm.params.metric} UPGMA order; darker = higher identity"
linear(data, f"Synteny — {len(tracks)} genomes", subtitle, [sm.output.pdf, sm.output.png])
