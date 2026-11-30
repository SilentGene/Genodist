# SPDX-License-Identifier: AGPL-3.0-or-later
"""ANI from blastn tabular output.

NOTE (PLAN R8/R9, phase 2): algorithm ported unchanged from the original scripts/utils.py.
"""

import sys


def cal_ani(blast_output, len_cut=100):
    """Mean identity of the best hit of each query fragment (outfmt 6)."""
    cvg_cut = 70
    sum_id = 0.0
    count = 0
    seen = set()
    with open(blast_output) as bl:
        for line in bl:
            cols = line.rstrip("\n").split("\t")
            qseqid, pident, length = cols[0], float(cols[2]), int(cols[3])
            if length < len_cut:
                continue
            if qseqid in seen:
                continue  # only use best hit for every query segment
            seen.add(qseqid)
            if (length * 100 / 1020) < cvg_cut:
                continue
            sum_id += pident
            count += 1
    if count == 0:
        print(f"No valid hits found in BLAST result {blast_output}. ANI value is set to 0", file=sys.stderr)
        return 0.0
    return sum_id / count


def write_value(outfile, genome1, genome2, value):
    with open(outfile, "a") as f:
        f.write(f"{genome1}\t{genome2}\t{value:2f}\n")
