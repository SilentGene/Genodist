# SPDX-License-Identifier: AGPL-3.0-or-later
"""genodist.core.synteny: alignment segments, plot data and plot planning."""

import numpy as np
import pytest

from genodist.core.ani import parse_anib_blast
from genodist.core.fasta import fragment_genome, read_fasta
from genodist.core.synteny import (
    Contig,
    Gene,
    Segment,
    coverage_text,
    pair_coverage,
    anib_segments,
    dotplot_data,
    fragment_origins,
    has_gene_coordinates,
    linear_data,
    linear_tracks,
    merge_blocks,
    module_plan,
    order_contigs,
    paf_segments,
    plot_outputs,
    prodigal_genes,
    profile_data,
    profile_track,
    rbh_segments,
    read_contigs,
    read_segments,
    scatter_points,
    synteny_plan,
    threshold_clusters,
    write_segments,
)


def seg(qc, qs, qe, rc, rs, re_, strand="+", ident=90.0):
    return Segment(qc, qs, qe, rc, rs, re_, strand, ident)


def blast_row(frag, sseqid, qs, qe, ss, se, pident=95.0, qlen=1020, slen=5000):
    length = qe - qs + 1
    # qseqid sseqid length mismatch pident nident qlen slen qstart qend sstart send positive ppos gaps
    return "\t".join(map(str, [frag, sseqid, length, int(length * (100 - pident) / 100), pident, 0, qlen, slen,
                               qs, qe, ss, se, 0, 0, 0])) + "\n"  # fmt: skip


def test_fragment_origins_match_fragment_genome(tmp_path):
    fasta = tmp_path / "g.fna"
    fasta.write_text(">c1 desc\n" + "A" * 2500 + "\n>c2\n" + "C" * 1100 + "\n")
    n = fragment_genome(fasta, tmp_path / "f.fna", 1020)
    contigs = read_contigs(fasta)
    assert contigs == [Contig("c1", 2500), Contig("c2", 1100)]
    origins = fragment_origins(contigs, 1020)
    assert len(origins) == n == 5
    assert origins == [("c1", 0), ("c1", 1020), ("c1", 2040), ("c2", 0), ("c2", 1020)]
    frags = [s for _, s in read_fasta(tmp_path / "f.fna")]
    assert [len(f) for f in frags] == [1020, 1020, 460, 1020, 80]


def test_anib_segments(tmp_path):
    blast = tmp_path / "b.tsv"
    blast.write_text(
        blast_row("frag00001", "r1", 1, 1020, 101, 1120)
        + blast_row("frag00001", "r1", 1, 1020, 3001, 4020)  # second hit of the same fragment: ignored
        + blast_row("frag00004", "r2", 11, 1000, 2000, 1011, pident=88.0, slen=3000)  # reverse, 2nd contig
        + blast_row("frag00005", "r1", 1, 100, 1, 100, qlen=1020)  # too short (< 70 % of fragment)
    )
    q = [Contig("q1", 2500), Contig("q2", 1100)]
    r = [Contig("r1", 5000), Contig("r2", 3000)]
    segs = anib_segments(blast, q, r)
    assert segs == [seg("q1", 1, 1020, "r1", 101, 1120, "+", 95.0), seg("q2", 11, 1000, "r2", 1011, 2000, "-", 88.0)]
    # the same fragments as the ANI calculation
    assert parse_anib_blast(blast, 3600)[2] == len(segs)


def test_anib_segments_resolves_rewritten_ids(tmp_path):
    blast = tmp_path / "b.tsv"
    blast.write_text(blast_row("frag00001", "NC_1.1", 1, 1020, 1, 1020, slen=5000))
    segs = anib_segments(blast, [Contig("q", 1020)], [Contig("ref|NC_1.1|", 5000)])
    assert segs[0].r_contig == "ref|NC_1.1|"


def test_paf_segments(tmp_path):
    paf = tmp_path / "a.paf"
    paf.write_text(
        "q1\t5000\t0\t1000\t+\tr1\t9000\t100\t1100\t950\t1000\t60\ttp:A:P\n"
        "q1\t5000\t2000\t3000\t-\tr1\t9000\t5000\t6000\t900\t1000\t60\ttp:A:P\n"
        "q1\t5000\t2000\t3000\t+\tr1\t9000\t7000\t8000\t900\t1000\t0\ttp:A:S\n"
    )
    assert paf_segments(paf) == [seg("q1", 1, 1000, "r1", 101, 1100, "+", 95.0),
                                 seg("q1", 2001, 3000, "r1", 5001, 6000, "-", 90.0)]  # fmt: skip


def test_segments_roundtrip(tmp_path):
    segs = [seg("a", 1, 10, "b", 5, 14, "-", 97.123)]
    write_segments(tmp_path / "s.tsv", segs)
    assert read_segments(tmp_path / "s.tsv") == segs


def test_prodigal_genes(tmp_path):
    faa = tmp_path / "p.faa"
    faa.write_text(">NZ_1.1_1 # 2 # 301 # 1 # ID=1_1;partial=10\nMKV*\n>empty_1 # 1 # 3 # 1 # x\n*\n"
                   ">NZ_1.1_2 # 400 # 999 # -1 # ID=1_2\nMAA\n")  # fmt: skip
    assert prodigal_genes(faa) == [Gene("NZ_1.1", 2, 301, 1), Gene("NZ_1.1", 400, 999, -1)]
    assert has_gene_coordinates(faa)
    plain = tmp_path / "plain.faa"
    plain.write_text(">WP_1.1 some protein\nMKV\n")
    assert prodigal_genes(plain) is None
    assert not has_gene_coordinates(plain)


def test_rbh_segments():
    qg = {"p1": Gene("c", 1, 300, 1), "p2": Gene("c", 400, 900, -1)}
    rg = {"p7": Gene("d", 1000, 1300, 1), "p9": Gene("d", 50, 500, 1)}
    segs = rbh_segments([("p1", "p7", 91.0), ("p2", "p9", 80.0)], qg, rg)
    assert segs == [seg("c", 1, 300, "d", 1000, 1300, "+", 91.0), seg("c", 400, 900, "d", 50, 500, "-", 80.0)]


def test_merge_blocks():
    segs = [
        seg("q", 1, 1000, "r", 1, 1000, ident=100.0),
        seg("q", 1001, 2000, "r", 1001, 2000, ident=90.0),  # collinear: merged
        seg("q", 2001, 3000, "r", 9001, 10000),  # jump on the reference: new block
        seg("q", 3001, 4000, "r", 20001, 21000, "-"),  # inverted run
        seg("q", 4001, 5000, "r", 19001, 20000, "-"),  # continues the inverted run
    ]
    blocks = merge_blocks(segs, max_gap=500)
    assert [(b.q_start, b.q_end, b.r_start, b.r_end, b.strand) for b in blocks] == [
        (1, 2000, 1, 2000, "+"), (2001, 3000, 9001, 10000, "+"), (3001, 5000, 19001, 21000, "-")]  # fmt: skip
    assert blocks[0].identity == pytest.approx(95.0)


def test_order_contigs_follows_reference():
    contigs = [Contig("a", 100), Contig("b", 100), Contig("c", 100)]
    segs = [seg("a", 1, 100, "r", 900, 999), seg("b", 1, 100, "r", 1, 100), seg("b", 1, 10, "r", 5000, 5010)]
    ordered = order_contigs(contigs, segs, {"r": 0})
    assert [c.name for c in ordered] == ["b", "a", "c"]  # c has no matches: last


def test_dotplot_data_reverse_runs_down():
    data = dotplot_data([seg("q", 101, 200, "r2", 1, 100, "-")], [Contig("q", 500)], [Contig("r1", 1000), Contig("r2", 500)])
    assert data["x"]["total"] == 1500 and data["y"]["total"] == 500
    assert data["segments"] == [[1001, 200, 1100, 101, "-", 90.0]]


def test_profile_track_bins():
    contigs = [Contig("r", 2500)]
    bins = profile_track([seg("q", 1, 1500, "r", 501, 2000, ident=90.0), seg("q", 1, 500, "r", 1, 500, ident=80.0)], contigs, 1000)
    assert [b[:2] for b in bins] == [[0, 1000], [1000, 2000], [2000, 2500]]
    assert bins[0][2] == pytest.approx(85.0) and bins[0][3] == 1.0
    assert bins[1][2] == pytest.approx(90.0) and bins[1][3] == 1.0
    assert bins[2][2] is None and bins[2][3] == 0.0
    data = profile_data("r", contigs, {"far": [], "near": [seg("q", 1, 2000, "r", 1, 2000)]})
    assert [t["name"] for t in data["tracks"]] == ["near", "far"]
    assert data["tracks"][0]["aligned"] == pytest.approx(80.0)


def test_linear_data():
    contigs = {"A": [Contig("a1", 1000)], "B": [Contig("b2", 400), Contig("b1", 600)]}
    links = {("B", "A"): [seg("b1", 1, 600, "a1", 1, 600), seg("b2", 1, 400, "a1", 601, 1000, "-")]}
    data = linear_data(["A", "B"], contigs, links, 100)
    # B's contigs are re-ordered to follow A: b1 first
    assert [c[0] for c in data["genomes"][1]["contigs"]] == ["b1", "b2"]
    assert data["links"][0]["blocks"] == [[1, 600, 1, 600, "+", 90.0], [601, 1000, 601, 1000, "-", 90.0]]


def test_synteny_plan():
    names = ["c", "a", "b"]
    plan = synteny_plan(names)
    assert plan.enabled and plan.dotplots == (("b", "a"), ("c", "a"), ("c", "b")) and plan.profiles == ("a", "b", "c")
    assert not synteny_plan(names, "never").enabled
    many = [f"g{i}" for i in range(8)]
    assert not synteny_plan(many).enabled
    assert len(synteny_plan(many, "always").dotplots) == 28
    ref = synteny_plan(many, reference="g3")
    assert ref.dotplots == tuple((g, "g3") for g in many if g != "g3") and ref.profiles == ("g3",)
    with pytest.raises(ValueError):
        synteny_plan(names, reference="x")
    files = plot_outputs("ANI", plan)
    assert "plots/ANI/linear.png" in files and "plots/ANI/dotplot/c_vs_b.pdf" in files and "plots/ANI/profile/a.png" in files


def test_module_plan_needs_gene_coordinates(tmp_path):
    plain = tmp_path / "x.faa"
    plain.write_text(">WP_1 protein\nMKV\n")
    prodigal = tmp_path / "y.faa"
    prodigal.write_text(">c_1 # 1 # 9 # 1 # ID=1_1\nMKV\n")
    plan = module_plan("aai", "protein", {"x": plain, "y": prodigal})
    assert not plan.enabled and "x" in plan.note
    plan = module_plan("pocp", "protein", {"y": prodigal, "z": prodigal})
    assert plan.enabled and plan.profiles == ()  # no identity profiles from genes
    assert module_plan("ani", "dna", {"a": plain, "b": plain}).profiles == ("a", "b")


def test_linear_tracks():
    names = ["a", "b", "c", "d"]
    values = np.array([[100, 99, 80, 70], [99, 100, 80, 70], [80, 80, 100, 75], [70, 70, 75, 100]], dtype=float)
    tracks = linear_tracks(names, values)
    assert sorted(tracks) == names and abs(tracks.index("a") - tracks.index("b")) == 1
    near = linear_tracks(names, values, reference="c", max_tracks=3)
    assert sorted(near) == ["a", "b", "c"]


def test_threshold_clusters():
    names = ["a", "b", "c", "d"]
    values = np.array([[100, 98, 80, np.nan], [97, 100, 80, 70], [80, 80, 100, 96], [np.nan, 70, 96, 100]])
    assert threshold_clusters(names, values, 95.0) == [1, 1, 2, 2]
    assert threshold_clusters(names, values, 99.0) == [1, 2, 3, 4]


def test_scatter_points(tmp_path):
    ani = tmp_path / "ANI_results.tsv"
    ani.write_text("genome1\tgenome2\tANI\tAF\na\tb\t97.5\t88.0\nb\ta\tNA\tNA\n")
    pts = scatter_points("ANI", ani)
    assert pts["points"] == [{"x": 88.0, "y": 97.5, "label": "a vs b"}] and pts["y_guide"] == 95.0
    pocp = tmp_path / "POCP_results.tsv"
    pocp.write_text("genome1\tgenome2\tPOCP\tconserved1\tconserved2\tproteins1\tproteins2\n"
                    "a\tb\t60.0\t1\t1\t500\t1000\nb\ta\t60.0\t1\t1\t1000\t500\n")  # fmt: skip
    pts = scatter_points("POCP", pocp)
    assert pts["points"] == [{"x": 50.0, "y": 60.0, "label": "a vs b"}] and pts["y_guide"] == 50.0


def test_pair_coverage(tmp_path):
    ani = tmp_path / "ANI_results.tsv"
    ani.write_text("genome1\tgenome2\tANI\tAF\tAF1\tAF2\na\tb\t97.0\t80.00\t80.00\tNA\n")
    cov = pair_coverage("ANI", ani)
    assert cov == {("a", "b"): (80.0, None)}
    assert coverage_text("ANI", "a", "b", cov[("a", "b")]) == "aligned: 80.0% of a, NA of b"
    assert coverage_text("ANI", "b", "c", None) == "aligned: NA of b, NA of c"
    pocp = tmp_path / "POCP_results.tsv"
    pocp.write_text("genome1\tgenome2\tPOCP\tconserved1\tconserved2\tproteins1\tproteins2\tconserved_frac1\tconserved_frac2\n"
                    "a\tb\t30.0\t2\t1\t4\t6\t50.00\t16.67\n")  # fmt: skip
    text = coverage_text("POCP", "a", "b", pair_coverage("POCP", pocp)[("a", "b")])
    assert text == "proteins conserved: 50.0% of a, 16.7% of b"
