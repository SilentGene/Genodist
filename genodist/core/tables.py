# SPDX-License-Identifier: AGPL-3.0-or-later
"""Shared helpers for pairwise result tables."""

import math
from pathlib import Path


def fmt(x: float, digits: int) -> str:
    """Format a number, writing NaN as ``NA``."""
    return "NA" if math.isnan(x) else f"{x:.{digits}f}"


def parse_float(s: str) -> float:
    return math.nan if s == "NA" else float(s)


def write_matrix(values: dict[tuple[str, str], float], names: list[str], path: str | Path, digits: int = 4) -> None:
    """Square matrix (rows = genome1/query, columns = genome2/reference); diagonal 100, missing NA."""
    with open(path, "w") as fh:
        fh.write("\t".join(["genome", *names]) + "\n")
        for a in names:
            cells = ["100" if a == b else fmt(values.get((a, b), math.nan), digits) for b in names]
            fh.write("\t".join([a, *cells]) + "\n")
