# SPDX-License-Identifier: AGPL-3.0-or-later
"""Distance matrices and trees from pairwise similarity matrices (ANI, AAI, POCP in %).

* Directional measures (ANIb) are symmetrised by averaging both directions; if only one
  direction is available it is used as is.
* distance = 100 - similarity. Missing pairs (e.g. below skani's ANI screen) get the largest
  observed distance, so they join the tree last.
* UPGMA (average linkage; rooted, ultrametric) and neighbour-joining (Saitou & Nei 1987;
  unrooted, negative branch lengths set to 0) trees are written in Newick format.
"""

import math
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import ClusterNode, linkage, to_tree
from scipy.spatial.distance import squareform


def read_matrix(path: str | Path) -> tuple[list[str], np.ndarray]:
    """Read a ``<METRIC>_matrix.tsv`` (first row/column = genome names; ``NA`` = missing)."""
    with open(path) as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    names = rows[0][1:]
    if [r[0] for r in rows[1:]] != names:
        raise ValueError(f"{path}: row and column names differ")
    values = np.array([[math.nan if v == "NA" else float(v) for v in r[1:]] for r in rows[1:]], dtype=float)
    return names, values


def symmetrize(values: np.ndarray) -> np.ndarray:
    """Mean of the two directions, ignoring NaN; diagonal = 100."""
    stacked = np.stack([values, values.T])
    with np.errstate(invalid="ignore"):
        counts = np.sum(~np.isnan(stacked), axis=0)
        sym = np.where(counts > 0, np.nansum(stacked, axis=0) / np.maximum(counts, 1), np.nan)
    np.fill_diagonal(sym, 100.0)
    return sym


def to_distance(similarity: np.ndarray) -> tuple[np.ndarray, int]:
    """``100 - similarity`` with missing values filled; returns (distance, number of filled cells)."""
    dist = 100.0 - similarity
    missing = np.isnan(dist)
    n_missing = int(missing.sum())
    if n_missing:
        observed = dist[~missing & ~np.eye(len(dist), dtype=bool)]
        dist[missing] = observed.max() if observed.size else 100.0
    np.fill_diagonal(dist, 0.0)
    return np.clip(dist, 0.0, None), n_missing


def _fmt_len(x: float) -> str:
    return f"{max(x, 0.0):.6g}"


def upgma_newick(dist: np.ndarray, names: list[str]) -> str:
    """Rooted UPGMA tree; branch lengths are in distance units (node height = merge distance / 2)."""
    if len(names) == 1:
        return f"{names[0]};"
    root = to_tree(linkage(squareform(dist, checks=False), method="average"))

    def walk(node: ClusterNode, parent_height: float) -> str:
        height = node.dist / 2.0
        length = _fmt_len(parent_height - height)
        if node.is_leaf():
            return f"{names[node.id]}:{length}"
        return f"({walk(node.left, height)},{walk(node.right, height)}):{length}"

    h = root.dist / 2.0
    return f"({walk(root.left, h)},{walk(root.right, h)});"


def nj_newick(dist: np.ndarray, names: list[str]) -> str:
    """Unrooted neighbour-joining tree (trifurcation at the last three nodes)."""
    d = np.array(dist, dtype=float)
    nodes = list(names)
    if len(nodes) == 1:
        return f"{nodes[0]};"
    if len(nodes) == 2:
        half = _fmt_len(d[0, 1] / 2)
        return f"({nodes[0]}:{half},{nodes[1]}:{half});"
    while len(nodes) > 3:
        n = len(nodes)
        r = d.sum(axis=1)
        q = (n - 2) * d - r[:, None] - r[None, :]
        np.fill_diagonal(q, np.inf)
        i, j = np.unravel_index(np.argmin(q), q.shape)  # first minimum -> deterministic
        i, j = min(i, j), max(i, j)
        li = 0.5 * d[i, j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = d[i, j] - li
        new = f"({nodes[i]}:{_fmt_len(li)},{nodes[j]}:{_fmt_len(lj)})"
        du = 0.5 * (d[i] + d[j] - d[i, j])
        keep = [k for k in range(n) if k not in (i, j)]
        d = np.vstack([np.hstack([d[np.ix_(keep, keep)], du[keep, None]]), np.append(du[keep], 0.0)])
        nodes = [nodes[k] for k in keep] + [new]
    a, b, c = nodes
    la = (d[0, 1] + d[0, 2] - d[1, 2]) / 2
    lb = (d[0, 1] + d[1, 2] - d[0, 2]) / 2
    lc = (d[0, 2] + d[1, 2] - d[0, 1]) / 2
    return f"({a}:{_fmt_len(la)},{b}:{_fmt_len(lb)},{c}:{_fmt_len(lc)});"


def write_distance_matrix(dist: np.ndarray, names: list[str], path: str | Path) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(["genome", *names]) + "\n")
        for name, row in zip(names, dist):
            fh.write("\t".join([name, *(f"{v:.4f}" for v in row)]) + "\n")


def build_trees(matrix_path, distance_path, upgma_path, nj_path) -> int:
    """Write distance matrix + UPGMA and NJ Newick trees; returns the number of filled missing cells."""
    names, values = read_matrix(matrix_path)
    dist, n_missing = to_distance(symmetrize(values))
    write_distance_matrix(dist, names, distance_path)
    Path(upgma_path).write_text(upgma_newick(dist, names) + "\n")
    Path(nj_path).write_text(nj_newick(dist, names) + "\n")
    return n_missing


def output_files(metric: str) -> list[str]:
    """Final result files of a module (relative to the output directory)."""
    return [
        f"{metric}_results.tsv",
        f"{metric}_matrix.tsv",
        f"{metric}_distance.tsv",
        f"{metric}_UPGMA.nwk",
        f"{metric}_NJ.nwk",
        f"{metric}_heatmap.pdf",
        f"{metric}_heatmap.png",
    ]
