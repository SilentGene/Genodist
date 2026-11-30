# SPDX-License-Identifier: AGPL-3.0-or-later
"""Clustered heatmap of a pairwise similarity matrix (Snakemake `script:`).

Input:  <METRIC>_matrix.tsv (rows = genome1/query, columns = genome2/reference, NA = missing)
Output: PDF and PNG. Rows and columns share one order from UPGMA clustering of the
symmetrised distance (100 - similarity), the same as <METRIC>_UPGMA.nwk.
Colour: one-hue sequential blue ramp (light = low, dark = high); NA cells are neutral grey.
"""

import math
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from scipy.cluster.hierarchy import linkage  # noqa: E402
from scipy.spatial.distance import squareform  # noqa: E402

from genodist.core.tree import read_matrix, symmetrize, to_distance  # noqa: E402

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

METRIC = snakemake.wildcards.metric  # noqa: F821
LABELS = {
    "ANI": "ANI (%)",
    "AAI": "AAI (%)",
    "POCP": "POCP (%)",
    "16S": "16S rRNA identity (%)",
    "bac120": "bac120 marker identity (%)",
    "ar53": "ar53 marker identity (%)",
    "UBCG": "UBCG marker identity (%)",
    "COG27": "COG27 marker identity (%)",
    "COG25": "COG25 marker identity (%)",
    "CoreGenome": "core-genome identity (%)",
    "GeneContent": "gene content similarity (Jaccard, %)",
}
# Sequential blue ramp, steps 100 -> 700 (light = low similarity, dark = high)
BLUES = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
NA_COLOR = "#e6e5e1"
INK = "#2b2b29"
ANNOTATE_MAX = 30  # write values in the cells up to this many genomes

names, values = read_matrix(snakemake.input[0])  # noqa: F821
n = len(names)
dist, n_missing = to_distance(symmetrize(values))
order_linkage = linkage(squareform(dist, checks=False), method="average") if n > 2 else None

observed = values[~np.isnan(values) & ~np.eye(n, dtype=bool)]
vmin = math.floor(observed.min()) if observed.size else 0.0
vmin = min(vmin, 99.0)
matrix = pd.DataFrame(values, index=names, columns=names)

annotate = n <= ANNOTATE_MAX
cell = 0.55 if annotate else max(0.12, min(0.4, 12.0 / n))
side = min(max(n * cell + 3.5, 6.0), 60.0)
font = 9 if n <= 12 else 7 if n <= 20 else 6 if n <= ANNOTATE_MAX else max(3, int(220 / n))
# Fixed sizes for the furniture (title, colour bar, axis titles), independent of the cell size
TITLE_FONT, CBAR_FONT, AXIS_FONT = 14, 10, 12
labels = matrix.map(lambda v: "NA" if np.isnan(v) else (f"{v:.1f}" if v < 100 else "100")) if annotate else False

cmap = LinearSegmentedColormap.from_list("genodist_blues", BLUES)
cmap.set_bad(NA_COLOR)

sns.set_theme(style="white", rc={"text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
grid = sns.clustermap(
    matrix,
    row_linkage=order_linkage,
    col_linkage=order_linkage,
    row_cluster=order_linkage is not None,
    col_cluster=order_linkage is not None,
    cmap=cmap,
    vmin=vmin,
    vmax=100,
    annot=labels,
    fmt="",
    annot_kws={"fontsize": font},
    linewidths=1 if annotate else 0,
    linecolor="white",
    figsize=(side, side),
    dendrogram_ratio=(min(0.12, 2.0 / side), 1.0 / side),  # ~2 in row dendrogram, ~1 in top strip
    cbar_kws={"orientation": "horizontal"},
    xticklabels=True,
    yticklabels=True,
)
ax = grid.ax_heatmap
ax.set_facecolor(NA_COLOR)  # NaN cells are not drawn, so the background shows through
if annotate:  # seaborn does not annotate NaN cells: label them explicitly
    order = grid.dendrogram_row.reordered_ind if order_linkage is not None else list(range(n))
    for r, i in enumerate(order):
        for c, j in enumerate(order):
            if np.isnan(values[i, j]):
                ax.text(c + 0.5, r + 0.5, "NA", ha="center", va="center", fontsize=font, color=INK)
ax.set_xlabel("genome2 (reference)" if METRIC == "ANI" else "", fontsize=AXIS_FONT)
ax.set_ylabel("genome1 (query)" if METRIC == "ANI" else "", fontsize=AXIS_FONT)
ax.tick_params(axis="both", labelsize=font + 1, length=0)
plt.setp(ax.get_xticklabels(), rotation=90)
plt.setp(ax.get_yticklabels(), rotation=0)
for spine in ax.spines.values():
    spine.set_visible(False)
# Rows and columns share one order, so the left dendrogram suffices; the top strip holds the
# horizontal colour bar instead of a duplicate column dendrogram.
grid.ax_col_dendrogram.set_visible(False)
hm = ax.get_position()
top = grid.ax_col_dendrogram.get_position()
bar_h = 0.18 / side  # ~0.18 in tall
grid.ax_cbar.set_position([hm.x0, top.y0 + 0.15 / side, min(hm.width * 0.4, 4.0 / side), bar_h])
grid.ax_cbar.xaxis.tick_top()  # tick labels above the bar, clear of the heatmap
grid.ax_cbar.tick_params(labelsize=CBAR_FONT, length=2)
grid.ax_cbar.text(1.03, 0.5, LABELS.get(METRIC, METRIC), transform=grid.ax_cbar.transAxes,
                  ha="left", va="center", fontsize=CBAR_FONT + 1, color=INK)  # fmt: skip
for spine in grid.ax_cbar.spines.values():
    spine.set_visible(False)
title = f"{METRIC} — {n} genomes"
if n_missing:
    title += f" ({n_missing} pairs not estimated: NA)"
grid.figure.suptitle(title, fontsize=TITLE_FONT, color=INK, x=hm.x0, ha="left", y=top.y1 + 0.35 / side)

for out in snakemake.output:  # noqa: F821
    grid.savefig(out, dpi=200 if n <= 100 else 120, bbox_inches="tight")
