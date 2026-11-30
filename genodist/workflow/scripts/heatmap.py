# SPDX-License-Identifier: AGPL-3.0-or-later
"""Clustered heatmap of a pairwise identity table (Snakemake `script:`).

Input: TSV with a header; columns 1-3 = genome1, genome2, value (ANI/AAI in %).
(Improvements for many genomes are planned in PLAN phase 5.)
"""

import sys

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

sys.stderr = open(snakemake.log[0], "w")  # noqa: F821 - script runs in its own process

data = pd.read_csv(snakemake.input[0], sep="\t", header=0)  # noqa: F821
genomes = sorted(set(data.iloc[:, 0]) | set(data.iloc[:, 1]))
index = {g: i for i, g in enumerate(genomes)}
values = np.full((len(genomes), len(genomes)), np.nan)
for g1, g2, value in data.iloc[:, :3].itertuples(index=False):
    values[index[g1], index[g2]] = float(value)
np.fill_diagonal(values, 100.0)
matrix = pd.DataFrame(values, index=genomes, columns=genomes)

grid = sns.clustermap(matrix, annot=True, cmap="coolwarm", fmt=".2f", figsize=(12, 12))
grid.savefig(snakemake.output[0])  # noqa: F821
