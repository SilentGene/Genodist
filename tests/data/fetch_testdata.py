#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Download the GenoDist test genomes listed in accessions.tsv from NCBI Datasets.

Writes <outdir>/genomes/<name>.fna and <outdir>/proteins/<name>.faa (default outdir: this directory).
Already-downloaded genomes are skipped. Requires internet access only.
If HTTPS fails with a certificate error, point SSL_CERT_FILE at your system CA bundle.
"""

import argparse
import io
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
API = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
    "?include_annotation_type=GENOME_FASTA&include_annotation_type=PROT_FASTA"
)


def read_accessions(path: Path) -> list[tuple[str, str]]:
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("name\t"):
            continue
        name, acc = line.split("\t")[:2]
        rows.append((name, acc))
    return rows


def download(url: str, retries: int = 4) -> bytes:
    for attempt in range(1, retries + 1):
        try:
            with urllib.request.urlopen(url, timeout=300) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001 - retry on any network error
            if attempt == retries:
                raise
            print(f"  retry {attempt}/{retries - 1} after error: {exc}", file=sys.stderr)
            time.sleep(5 * attempt)
    raise AssertionError("unreachable")


def fetch_one(name: str, acc: str, outdir: Path) -> None:
    fna = outdir / "genomes" / f"{name}.fna"
    faa = outdir / "proteins" / f"{name}.faa"
    if fna.exists() and faa.exists():
        print(f"[skip] {name} ({acc})")
        return
    print(f"[get ] {name} ({acc})")
    with zipfile.ZipFile(io.BytesIO(download(API.format(acc=acc)))) as zf:
        members = zf.namelist()
        genomic = [m for m in members if m.endswith("_genomic.fna")]
        protein = [m for m in members if m.endswith("/protein.faa")]
        if len(genomic) != 1 or len(protein) != 1:
            raise RuntimeError(f"{acc}: unexpected archive content: {members}")
        fna.write_bytes(zf.read(genomic[0]))
        faa.write_bytes(zf.read(protein[0]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-a", "--accessions", type=Path, default=HERE / "accessions.tsv")
    ap.add_argument("-o", "--outdir", type=Path, default=HERE)
    args = ap.parse_args()
    for sub in ("genomes", "proteins"):
        (args.outdir / sub).mkdir(parents=True, exist_ok=True)
    for name, acc in read_accessions(args.accessions):
        fetch_one(name, acc, args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
