# SPDX-License-Identifier: AGPL-3.0-or-later
"""GenoDist: genomic distance analysis among multiple genomes."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("genodist")  # single source of truth: pyproject.toml
except PackageNotFoundError:  # running from a source tree that is not installed
    __version__ = "0+unknown"

__author__ = "Heyu Lin"
