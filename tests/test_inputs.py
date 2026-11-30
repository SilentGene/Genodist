# SPDX-License-Identifier: AGPL-3.0-or-later
import pytest

from genodist.inputs import DNA_EXTS, PROTEIN_EXTS, InputError, discover


def touch(d, *names):
    for n in names:
        (d / n).write_text(">x\nACGT\n")


def test_autodetect_extension(tmp_path):
    touch(tmp_path, "a.fna", "b.fna", "notes.txt")
    found = discover(tmp_path, None, DNA_EXTS)
    assert sorted(found) == ["a", "b"]
    assert found["a"] == (tmp_path / "a.fna").resolve()


def test_synthetic_data(synth_genomes, synth_proteins):
    assert sorted(discover(synth_genomes, None, DNA_EXTS)) == ["synA", "synB", "synC"]
    assert sorted(discover(synth_proteins, None, PROTEIN_EXTS)) == ["synA", "synB", "synC"]


def test_ambiguous_extension_needs_ext(tmp_path):
    touch(tmp_path, "a.fna", "b.fna", "c.fa", "d.fa")
    with pytest.raises(InputError, match="--ext"):
        discover(tmp_path, None, DNA_EXTS)
    assert sorted(discover(tmp_path, ".fa", DNA_EXTS)) == ["c", "d"]


def test_names_keep_inner_dots(tmp_path):
    touch(tmp_path, "GCF_000008725.1.fna", "x.y.fna")
    assert sorted(discover(tmp_path, "fna", DNA_EXTS)) == ["GCF_000008725.1", "x.y"]


@pytest.mark.parametrize("bad", ["a b.fna", "a{1}.fna", "-x.fna"])
def test_bad_names_rejected(tmp_path, bad):
    touch(tmp_path, "ok.fna", bad)
    with pytest.raises(InputError, match="rename"):
        discover(tmp_path, "fna", DNA_EXTS)


def test_needs_two_genomes(tmp_path):
    touch(tmp_path, "a.fna")
    with pytest.raises(InputError, match="At least 2"):
        discover(tmp_path, None, DNA_EXTS)


def test_missing_dir_and_empty(tmp_path):
    with pytest.raises(InputError, match="does not exist"):
        discover(tmp_path / "nope", None, DNA_EXTS)
    with pytest.raises(InputError, match="No FASTA"):
        discover(tmp_path, None, DNA_EXTS)
    with pytest.raises(InputError, match=r"No '\*\.faa'"):
        discover(tmp_path, "faa", PROTEIN_EXTS)
