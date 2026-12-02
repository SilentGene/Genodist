# SPDX-License-Identifier: AGPL-3.0-or-later
"""Dot plot of one genome pair (Snakemake `script:`)."""

import sys

from genodist.core.synteny import coverage_text, dotplot_data, pair_coverage, read_contigs_table, read_segments
from genodist.plotting import dotplot

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

sm = snakemake  # noqa: F821
segments = read_segments(sm.input.segments)
data = dotplot_data(segments, read_contigs_table(sm.input.qc), read_contigs_table(sm.input.rc))
query, ref = sm.wildcards.query, sm.wildcards.ref
coverage = pair_coverage(sm.params.metric, sm.input.results).get((query, ref))
subtitle = f"{len(segments):,} {sm.params.label}\n{coverage_text(sm.params.metric, query, ref, coverage)}"
dotplot(data, query, ref, subtitle, [sm.output.pdf, sm.output.png])
