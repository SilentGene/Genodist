# SPDX-License-Identifier: AGPL-3.0-or-later
"""FASTA helpers."""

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


def prepare_proteins(fasta_file: str | Path, output_file: str | Path) -> int:
    """Write proteins with short unique IDs (``p1``, ``p2``, ...) and without terminal stop ``*``.

    Original headers are irrelevant for AAI/POCP and are often long or non-unique, which
    trips up makeblastdb/diamond. Empty sequences are dropped.

    Returns:
        number of proteins written
    """
    n = 0
    with open(output_file, "w") as out:
        for _, seq in read_fasta(fasta_file):
            seq = seq.rstrip("*")
            if seq:
                n += 1
                out.write(f">p{n}\n{seq}\n")
    return n


def count_sequences(path: str | Path) -> int:
    with open(path) as fh:
        return sum(1 for line in fh if line.startswith(">"))
