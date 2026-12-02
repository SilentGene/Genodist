# SPDX-License-Identifier: AGPL-3.0-or-later
"""Identity of every other genome along one reference genome (Snakemake `script:`)."""

import sys

from genodist.core.synteny import profile_data, read_contigs_table, read_segments
from genodist.plotting import profile

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

sm = snakemake  # noqa: F821
tracks = {q: read_segments(p) for q, p in zip(sm.params.queries, sm.input.segments)}
profile(profile_data(sm.wildcards.ref, read_contigs_table(sm.input.rc), tracks), [sm.output.pdf, sm.output.png])
