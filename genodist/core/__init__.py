# SPDX-License-Identifier: AGPL-3.0-or-later
"""Pure-Python computation used by the workflow rules.

Functions here must not depend on Snakemake or the current working directory so that
they can be unit-tested and, later, reused outside the pipeline (e.g. a web front end).
"""
