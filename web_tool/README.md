# GenoDist web

A static web page that computes **ANI (ANIb), AAI and POCP** between genomes entirely in the browser —
sequences are never uploaded. It runs the same algorithms as the command-line tool and gives identical
results (checked on the test genomes against pyani, CompareM-style AAI and POCP-nf):

* BLAST+ 2.17 and DIAMOND 2.2.8 compiled to WebAssembly by [biowasm](https://biowasm.com), run in
  parallel WebWorkers with [Aioli](https://github.com/biowasm/aioli);
* the GenoDist Python code (`genodist/core`) running in [Pyodide](https://pyodide.org), with
  [pyrodigal](https://github.com/althonos/pyrodigal) for gene prediction.

Suited to small sets (up to ~10–20 bacterial genomes). On the six ~1 Mb test genomes, ANI + AAI + POCP take
about 40 s with 4 workers.

## Run locally

```bash
python web_tool/build_core.py          # copy genodist/core into web_tool/py/ (not committed)
python -m http.server -d web_tool 8000 # then open http://localhost:8000
```

The page loads biowasm tools and Pyodide from their CDNs, so it needs internet access.

## Deploy

`.github/workflows/pages.yml` runs `build_core.py` and publishes `web_tool/` to GitHub Pages on every push to
`main` that touches the web tool or `genodist/core`. Enable it once under
*Settings → Pages → Build and deployment → Source: GitHub Actions*.

## Test

`tests/e2e.mjs` serves the page, uploads FASTA files and runs the analyses in headless Chromium
(Playwright), writing all result files for comparison with the command-line tool:

```bash
npm install playwright-core && npx playwright install chromium
node web_tool/tests/e2e.mjs out/ ani,aai,pocp diamond tests/data/genomes/*.fna
```

`tests/test_webapi.py` (pytest, run with the rest of the test suite) checks the Python layer.

## Notes

* BLAST databases are built in version 4 format (`-blastdb_version 4`): version 5 needs LMDB/mmap,
  which is not available in WebAssembly.
* makeblastdb is used as Aioli's base module: with the separate `base/1.0.0` module the other tools
  ran without producing output.
