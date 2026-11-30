# SPDX-License-Identifier: AGPL-3.0-or-later
"""FASTA helpers."""

import hashlib
from collections.abc import Iterator
from pathlib import Path


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield ``(header, sequence)`` pairs; the header excludes the leading '>'."""
    header, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:], []
            elif header is None:
                raise ValueError(f"{path}: sequence data before the first '>' header")
            else:
                chunks.append(line)
    if header is not None:
        yield header, "".join(chunks)


def fasta_length(path: str | Path) -> int:
    """Total number of residues in a FASTA file."""
    return sum(len(seq) for _, seq in read_fasta(path))


def fragment_genome(fasta_file: str | Path, fragment_file: str | Path, fragment_length: int = 1020) -> int:
    """Cut every sequence into consecutive, non-overlapping fragments (ANIb, Goris et al. 2007).

    The trailing piece of each sequence is kept even if shorter than ``fragment_length``
    (as in JSpecies/pyani). Fragments are named ``frag00001``, ``frag00002``, ...

    Returns:
        number of fragments written
    """
    if fragment_length < 1:
        raise ValueError("fragment_length must be positive")
    n = 0
    with open(fragment_file, "w") as out:
        for _, seq in read_fasta(fasta_file):
            for start in range(0, len(seq), fragment_length):
                n += 1
                out.write(f">frag{n:05d}\n{seq[start : start + fragment_length]}\n")
    return n


def rename_fasta_headers(fasta_file, output_file):
    """Replace every header with ``<md5(path)>_<n>`` so IDs are short and unique."""
    file_hash = hashlib.md5(str(fasta_file).encode("utf-8")).hexdigest()
    with open(fasta_file) as f, open(output_file, "w") as out:
        n = 0
        for line in f:
            if line.startswith(">"):
                n += 1
                out.write(f">{file_hash}_{n}\n")
            else:
                out.write(line)
    return n
