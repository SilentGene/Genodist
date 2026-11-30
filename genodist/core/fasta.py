# SPDX-License-Identifier: AGPL-3.0-or-later
"""FASTA helpers."""

import hashlib


def split_genome(fasta_file, chunk_file, chop_len=1000, min_len=700, step=200):
    """Split each sequence of a FASTA file into fragments and write them to ``chunk_file``.

    NOTE (PLAN R8, phase 2): this sliding-window scheme is not standard ANIb and drops
    contig tails; it is kept unchanged until the ANI rewrite.

    Returns:
        int: number of fragments written
    """
    chunk_count = 0
    file_hash = hashlib.md5(str(fasta_file).encode("utf-8")).hexdigest()

    def emit(sequence, out_f):
        nonlocal chunk_count
        for i in range(0, len(sequence) - chop_len + 1, step):
            chunk = sequence[i : i + chop_len]
            if len(chunk) >= min_len:
                chunk_count += 1
                out_f.write(f">{file_hash}_{chunk_count}\n{chunk}\n")

    with open(chunk_file, "w") as out_f, open(fasta_file) as in_f:
        seq = []
        for line in in_f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq:
                    emit("".join(seq), out_f)
                seq = []
            else:
                seq.append(line)
        if seq:
            emit("".join(seq), out_f)
    return chunk_count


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
