# GenoDist web

A static web page that computes **ANI (ANIb), AAI and POCP** between genomes entirely in the browser —
sequences are never uploaded. Besides the heatmaps it draws the comparison plots of the command-line tool
(scatter plot of all pairs, dot plots, identity profiles and linear synteny), from the same
`genodist.core.synteny` code; any genome can be chosen as the reference. Hovering over a heatmap cell, and the dot plot
subtitle, show the coverage of both genomes (aligned fraction for ANI, proteins with an ortholog for AAI,
conserved proteins for POCP). It runs the same algorithms as the command-line tool and gives identical
results (checked on the test genomes against pyani, CompareM-style AAI and POCP-nf):

* BLAST+ 2.17 and DIAMOND 2.2.8 compiled to WebAssembly by [biowasm](https://biowasm.com), run in
  parallel WebWorkers with [Aioli](https://github.com/biowasm/aioli);
* the GenoDist Python code (`genodist/core`) running in [Pyodide](https://pyodide.org), with
  [pyrodigal](https://github.com/althonos/pyrodigal) for gene prediction.

Suited to small sets (up to ~10–20 bacterial genomes). On the six ~1 Mb test genomes, ANI + AAI + POCP take
about 40 s with 4 workers. *Parallel workers* (1 to the number of CPU cores, default cores − 1, at most 4)
only changes the speed, not the results; each worker holds its own copy of the tools and genomes, so
lower it if the tab runs out of memory.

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
(Playwright), writing all result files and a screenshot of every plot, for comparison with the command-line tool:

```bash
npm install playwright-core && npx playwright install chromium
node web_tool/tests/e2e.mjs out/ ani,aai,pocp diamond tests/data/genomes/*.fna
COLOR_SCHEME=dark node web_tool/tests/e2e.mjs ...   # check the dark theme
```

`tests/test_webapi.py` (pytest, run with the rest of the test suite) checks the Python layer.

## Notes

* BLAST databases are built in version 4 format (`-blastdb_version 4`): version 5 needs LMDB/mmap,
  which is not available in WebAssembly.
* makeblastdb is used as Aioli's base module: with the separate `base/1.0.0` module the other tools
  ran without producing output.
* The fonts (Instrument Sans and Newsreader, SIL Open Font License 1.1, licences in `fonts/`) are served
  from this site, not from Google Fonts. The only other hosts the page contacts are biowasm.com (BLAST+ and
  DIAMOND) and cdn.jsdelivr.net (Pyodide), to download code; sequences never leave the browser.
