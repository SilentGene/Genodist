# SPDX-License-Identifier: AGPL-3.0-or-later
import sys

from ruamel.yaml import YAML

from genodist import runner


def test_available_cpus_respects_scheduler(monkeypatch):
    for var in runner.SCHEDULER_CPU_VARS:
        monkeypatch.delenv(var, raising=False)
    unrestricted = runner.available_cpus()
    assert unrestricted >= 1
    monkeypatch.setenv("NCPUS", "1")
    assert runner.available_cpus() == 1
    monkeypatch.setenv("NCPUS", "not-a-number")
    assert runner.available_cpus() == unrestricted


def test_write_config(tmp_path):
    cfg = {"mode": "ani", "input_type": "dna", "genomes": {"a": "/x/a.fna"}}
    path = runner.write_config(tmp_path / "out", cfg)
    assert path == tmp_path / "out" / "config.yaml"
    assert YAML(typ="safe").load(path.read_text()) == cfg


def test_snakemake_command(tmp_path):
    cmd = runner.snakemake_command(tmp_path / "c.yaml", tmp_path, 3, dry_run=True, extra_args=["--forceall"])
    assert cmd[:3] == [sys.executable, "-m", "snakemake"]
    assert cmd[cmd.index("--snakefile") + 1] == str(runner.SNAKEFILE)
    assert cmd[cmd.index("--directory") + 1] == str(tmp_path)
    assert cmd[cmd.index("--cores") + 1] == "3"
    assert "--dry-run" in cmd and cmd[-1] == "--forceall"
    assert runner.SNAKEFILE.is_file()
