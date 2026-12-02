#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Copy the GenoDist computation modules into web_tool/py/ for the browser (Pyodide).

The web tool runs exactly the same Python code as the command-line tool; this script copies it
instead of duplicating it. Run it before serving web_tool/ locally; the GitHub Pages workflow runs
it before deploying. The copies (web_tool/py/genodist/) are not committed.
"""

import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "genodist"
DEST = HERE / "py" / "genodist"
# pure-Python modules (numpy/scipy only) used by the web tool
MODULES = ["__init__.py", "core/__init__.py", "core/fasta.py", "core/ani.py", "core/aai.py",
           "core/pocp.py", "core/synteny.py", "core/tables.py", "core/tree.py"]  # fmt: skip


def main() -> None:
    if DEST.exists():
        shutil.rmtree(DEST)
    for rel in MODULES:
        (DEST / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(SRC / rel, DEST / rel)
    # the page fetches these files into Pyodide's virtual file system
    files = [f"genodist/{m}" for m in MODULES] + ["webapi.py"]
    (HERE / "py" / "manifest.json").write_text(json.dumps(files, indent=1) + "\n")
    print(f"copied {len(MODULES)} modules to {DEST}")


if __name__ == "__main__":
    main()
