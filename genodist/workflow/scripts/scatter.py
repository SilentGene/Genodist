# SPDX-License-Identifier: AGPL-3.0-or-later
"""Summary scatter plot of a pairwise module (Snakemake `script:`)."""

import sys

from genodist.core.synteny import scatter_points
from genodist.plotting import scatter

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

metric = snakemake.params.metric  # noqa: F821
scatter(scatter_points(metric, snakemake.input[0]), metric, [snakemake.output.pdf, snakemake.output.png])  # noqa: F821
