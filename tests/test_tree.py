# SPDX-License-Identifier: AGPL-3.0-or-later
import math
import re

import numpy as np
import pytest

from genodist.core.tree import build_trees, nj_newick, read_matrix, symmetrize, to_distance, upgma_newick

# Saitou & Nei-style textbook example (Wikipedia "Neighbor joining")
NAMES = list("abcde")
D = np.array(
    [[0, 5, 9, 9, 8], [5, 0, 10, 10, 9], [9, 10, 0, 8, 7], [9, 10, 8, 0, 3], [8, 9, 7, 3, 0]], dtype=float
)


def leaves(newick):
    return sorted(re.findall(r"[(,]([A-Za-z0-9._-]+):", newick))


def test_nj_textbook_example():
    assert nj_newick(D, NAMES) == "(d:2,e:1,(c:4,(a:2,b:3):3):2);"


def test_upgma_example():
    tree = upgma_newick(D, NAMES)
    assert tree == "((a:2.5,b:2.5):2.08333,(c:3.75,(d:1.5,e:1.5):2.25):0.833333);"
    assert leaves(tree) == NAMES


def test_small_trees():
    d2 = np.array([[0, 4.0], [4.0, 0]])
    assert nj_newick(d2, ["x", "y"]) == "(x:2,y:2);"
    assert upgma_newick(d2, ["x", "y"]) == "(x:2,y:2);"
    d3 = np.array([[0, 2, 4], [2, 0, 4], [4, 4, 0]], float)
    assert nj_newick(d3, ["x", "y", "z"]) == "(x:1,y:1,z:3);"


def test_symmetrize_and_distance():
    v = np.array([[100, 98, np.nan], [96, 100, np.nan], [np.nan, 80, 100]])
    s = symmetrize(v)
    assert s[0, 1] == s[1, 0] == pytest.approx(97)
    assert s[1, 2] == s[2, 1] == 80  # only one direction available
    assert math.isnan(s[0, 2])
    dist, n_missing = to_distance(s)
    assert n_missing == 2
    assert dist[0, 2] == dist[2, 0] == pytest.approx(20)  # filled with the largest observed distance
    assert np.all(np.diag(dist) == 0)


def test_build_trees_from_matrix(tmp_path):
    m = tmp_path / "ANI_matrix.tsv"
    m.write_text("genome\ta\tb\tc\na\t100\t99\tNA\nb\t99\t100\t80\nc\tNA\t80\t100\n")
    names, values = read_matrix(m)
    assert names == ["a", "b", "c"] and math.isnan(values[0, 2])
    out = [tmp_path / f for f in ("d.tsv", "u.nwk", "n.nwk")]
    assert build_trees(m, *out) == 2
    assert out[0].read_text().splitlines()[1] == "a\t0.0000\t1.0000\t20.0000"
    for nwk in out[1:]:
        assert leaves(nwk.read_text()) == ["a", "b", "c"]
