# SPDX-License-Identifier: AGPL-3.0-or-later
# Shared reporting for every pairwise module: distance matrix, UPGMA/NJ trees and heatmap,
# all derived from <METRIC>_matrix.tsv.
from genodist.core.tree import build_trees


wildcard_constraints:
    metric="ANI|AAI|POCP|16S|bac120|ar53|UBCG|COG27|COG25|CoreGenome|GeneContent",


rule distance_trees:
    input:
        "{metric}_matrix.tsv",
    output:
        distance="{metric}_distance.tsv",
        upgma="{metric}_UPGMA.nwk",
        nj="{metric}_NJ.nwk",
    log:
        "logs/report/{metric}_trees.log",
    run:
        n_missing = build_trees(input[0], output.distance, output.upgma, output.nj)
        with open(log[0], "w") as fh:
            print(f"{n_missing} missing matrix cells filled with the largest observed distance", file=fh)


rule heatmap:
    input:
        "{metric}_matrix.tsv",
    output:
        pdf="{metric}_heatmap.pdf",
        png="{metric}_heatmap.png",
    log:
        "logs/report/{metric}_heatmap.log",
    script:
        "../scripts/heatmap.py"
