# SPDX-License-Identifier: AGPL-3.0-or-later
"""Locate input genome / proteome files."""

import re
from collections import defaultdict
from pathlib import Path

DNA_EXTS = ("fna", "fa", "fasta", "fas", "fsa", "ffn")
PROTEIN_EXTS = ("faa", "fa", "fasta", "fas")
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


class InputError(Exception):
    """Invalid user input; the message is shown to the user as-is."""


def discover(directory: Path, ext: str | None, candidates: tuple[str, ...]) -> dict[str, Path]:
    """Map genome name -> absolute file path for FASTA files in ``directory``.

    If ``ext`` is None it is inferred from ``candidates``; exactly one candidate
    extension must be present, otherwise the user has to pass ``--ext``.
    """
    directory = Path(directory).resolve()
    if not directory.is_dir():
        raise InputError(f"Input directory does not exist: {directory}")

    by_ext: dict[str, list[Path]] = defaultdict(list)
    for p in sorted(directory.iterdir()):
        if p.is_file() and not p.name.startswith("."):
            by_ext[p.name.rsplit(".", 1)[-1] if "." in p.name else ""].append(p)

    if ext is None:
        found = [e for e in candidates if by_ext.get(e)]
        if not found:
            raise InputError(
                f"No FASTA files found in {directory} (looked for: {', '.join('.' + e for e in candidates)}). "
                "Use --ext to set the file extension."
            )
        if len(found) > 1:
            raise InputError(
                f"Several FASTA extensions found in {directory}: {', '.join('.' + e for e in found)}. "
                "Use --ext to choose one."
            )
        ext = found[0]
    ext = ext.lstrip(".")

    files = by_ext.get(ext, [])
    if not files:
        raise InputError(f"No '*.{ext}' files found in {directory}")

    genomes: dict[str, Path] = {}
    bad = []
    for p in files:
        name = p.name[: -(len(ext) + 1)]
        if not NAME_RE.match(name):
            bad.append(p.name)
        genomes[name] = p
    if bad:
        raise InputError(
            "File names may only contain letters, digits, '.', '_' and '-' (and must start with a letter "
            f"or digit). Please rename: {', '.join(bad)}"
        )
    if len(genomes) < 2:
        raise InputError(f"At least 2 genomes are needed, found {len(genomes)} '*.{ext}' file(s) in {directory}")
    return genomes
