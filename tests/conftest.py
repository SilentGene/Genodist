# SPDX-License-Identifier: AGPL-3.0-or-later
import os
import shutil
from pathlib import Path

import pytest

DATA = Path(__file__).resolve().parent / "data"
SYNTH = DATA / "synthetic"


@pytest.fixture
def synth_genomes() -> Path:
    return SYNTH / "genomes"


@pytest.fixture
def synth_proteins() -> Path:
    return SYNTH / "proteins"


def pytest_collection_modifyitems(config, items):
    missing_tools = [t for t in ("blastn", "blastp", "makeblastdb", "prodigal") if shutil.which(t) is None]
    have_realdata = (DATA / "genomes").is_dir() and (DATA / "proteins").is_dir()
    run_realdata = os.environ.get("GENODIST_REALDATA") == "1"
    for item in items:
        if "workflow" in item.keywords and missing_tools:
            item.add_marker(pytest.mark.skip(reason=f"missing tools: {', '.join(missing_tools)}"))
        if "realdata" in item.keywords:
            if not have_realdata:
                item.add_marker(pytest.mark.skip(reason="run `pixi run fetch-testdata` first"))
            elif not run_realdata:
                item.add_marker(pytest.mark.skip(reason="set GENODIST_REALDATA=1 to run real-data tests"))
