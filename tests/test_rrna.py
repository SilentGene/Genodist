# SPDX-License-Identifier: AGPL-3.0-or-later
"""16S rRNA: unit tests and an end-to-end run on small genomes carrying real 16S genes."""

import csv
import random
import shutil

import pytest
from typer.testing import CliRunner

from genodist.cli import app
from genodist.core.fasta import read_fasta
from genodist.core.rrna import longest_16s, pairwise_identity, parse_barrnap_16s, reverse_complement

from .conftest import DATA

cli = CliRunner()

GFF = """##gff-version 3
c1\tbarrnap:0.9\trRNA\t11\t20\t0\t+\t.\tName=16S_rRNA;product=16S ribosomal RNA
c1\tbarrnap:0.9\trRNA\t31\t45\t0\t-\t.\tName=16S_rRNA;product=16S ribosomal RNA (partial);note=aligned only 50 percent
c1\tbarrnap:0.9\trRNA\t50\t99\t0\t+\t.\tName=23S_rRNA;product=23S ribosomal RNA
"""


def test_parse_and_longest(tmp_path):
    gff = tmp_path / "g.gff"
    gff.write_text(GFF)
    hits = parse_barrnap_16s(gff)
    assert [(h.start, h.end, h.strand, h.partial) for h in hits] == [(11, 20, "+", False), (31, 45, "-", True)]
    genome = tmp_path / "g.fna"
    seq = "".join(random.Random(1).choice("ACGT") for _ in range(120))
    genome.write_text(f">c1 some description\n{seq}\n")
    hit, s, copies = longest_16s(gff, genome)
    assert copies == 2 and hit.length == 15
    assert s == reverse_complement(seq[30:45])


def test_no_16s(tmp_path):
    gff = tmp_path / "g.gff"
    gff.write_text("##gff-version 3\n")
    assert longest_16s(gff, tmp_path / "unused.fna") == (None, "", 0)


def test_pairwise_identity():
    assert pairwise_identity("--ACGTACGT--", "AAACGTTCGTCC") == (87.5, 8)  # terminal overhangs ignored
    assert pairwise_identity("ACG-TA", "ACGGTA")[0] == pytest.approx(100 * 5 / 6)  # internal gap = difference
    assert pairwise_identity("ACGNTA", "ACGTTA") == (100.0, 5)  # ambiguous base skipped
    assert pairwise_identity("ACGU", "ACGT") == (100.0, 4)


def make_genomes(directory):
    """Random 6 kb backbones carrying one real 16S gene each (one on the minus strand) + one genome without."""
    rng = random.Random(7)
    directory.mkdir()
    rrna = dict(read_fasta(DATA / "rrna_16s.fna"))
    for i, (name, seq) in enumerate(rrna.items()):
        left = "".join(rng.choice("ACGT") for _ in range(3000))
        right = "".join(rng.choice("ACGT") for _ in range(3000))
        gene = reverse_complement(seq) if i == 1 else seq
        (directory / f"{name}.fna").write_text(f">{name}_contig\n{left}{gene}{right}\n")
    (directory / "no16S.fna").write_text(">x\n" + "".join(rng.choice("ACGT") for _ in range(8000)) + "\n")
    return list(rrna)


@pytest.mark.workflow
@pytest.mark.parametrize("tree", ["iqtree", "fasttree"])
def test_16s_workflow(tmp_path, tree):
    if shutil.which("barrnap") is None:
        pytest.skip("barrnap not installed")
    names = make_genomes(tmp_path / "genomes")
    out = tmp_path / "out"
    r = cli.invoke(app, ["16s", "-g", str(tmp_path / "genomes"), "-o", str(out), "--tree", tree, "-t", "4"])
    assert r.exit_code == 0, r.output
    with open(out / "16S_summary.tsv") as fh:
        summary = {row["genome"]: row for row in csv.DictReader(fh, delimiter="\t")}
    assert summary["no16S"]["status"].startswith("excluded")
    assert all(summary[n]["status"] == "used" for n in names)
    # the extracted gene is the inserted one in forward orientation (also for the minus-strand copy);
    # barrnap's boundaries may shift by a few bases with the flanking sequence
    extracted = dict(read_fasta(out / "16S_sequences.fna"))
    for name, inserted in read_fasta(DATA / "rrna_16s.fna"):
        got = extracted[name]
        assert (got in inserted or inserted in got) and abs(len(got) - len(inserted)) <= 5, name
    with open(out / "16S_results.tsv") as fh:
        ident = {(r["genome1"], r["genome2"]): float(r["identity"]) for r in csv.DictReader(fh, delimiter="\t")}
    assert len(ident) == 12
    assert 98 < ident[("Ctrachomatis_D_UW3", "Cmuridarum_Nigg")] < 99
    assert ident[("Ctrachomatis_D_UW3", "Wchondrophila_WSU86")] < 90
    tree_text = (out / f"16S_{tree}.nwk").read_text()
    assert all(n in tree_text for n in names) and "no16S" not in tree_text
    assert (out / "16S_heatmap.png").stat().st_size > 0


@pytest.mark.workflow
def test_16s_needs_three_genomes(tmp_path):
    if shutil.which("barrnap") is None:
        pytest.skip("barrnap not installed")
    make_genomes(tmp_path / "genomes")
    for f in sorted((tmp_path / "genomes").glob("C*.fna"))[:2]:
        f.unlink()  # leaves 2 genomes with a 16S gene + no16S
    r = cli.invoke(app, ["16s", "-g", str(tmp_path / "genomes"), "-o", str(tmp_path / "out"), "-t", "2"])
    assert r.exit_code != 0
    assert "2 genomes used" in (tmp_path / "out" / "logs" / "16s" / "collect.log").read_text()
