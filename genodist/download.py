# SPDX-License-Identifier: AGPL-3.0-or-later
"""Build the marker-gene HMM database used by ``genodist markers``.

The database directory holds one HMMER3 library per source (``pfam.hmm``, ``tigrfam.hmm``,
``cog27.hmm``) restricted to the models used by the marker sets in
:mod:`genodist.core.marker_sets`, plus ``manifest.json``. Sources:

* Pfam 33.1 and TIGRFAM 15.0 (the releases used by GTDB-Tk), streamed and filtered on the fly
  (~390 MB download, a few MB kept), or taken from an existing GTDB-Tk data directory;
* COG27: the curated sequences of Moody et al. (2022) are read from their figshare archive with
  HTTP range requests (only the 27 needed files, ~8 MB), aligned with MAFFT and turned into
  profiles with hmmbuild.
"""

import gzip
import json
import shutil
import struct
import subprocess
import tarfile
import tempfile
import time
import urllib.request
import zlib
from collections.abc import Callable, Iterable, Iterator
from datetime import date
from pathlib import Path

from genodist import __version__
from genodist.core.marker_sets import GTDB_PFAM_VERSIONS, MARKER_SETS, required_accessions

PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam33.1/Pfam-A.hmm.gz"
TIGRFAM_URL = "https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_15.0/TIGRFAMs_15.0_HMM.tar.gz"
MOODY_URL = "https://ndownloader.figshare.com/files/33972257"  # figshare 10.6084/m9.figshare.13395470 v6
MOODY_DIR = (
    "Data Supplement/Vertically_Evolving_Marker_analyses/Supp_27_54_95/supp_27/unaligned_sequences_after_HGT_removal/"
)
USER_AGENT = f"genodist/{__version__}"

Log = Callable[[str], None]


class DownloadError(Exception):
    pass


# ------------------------------------------------------------------ HTTP ---
def _request(url: str, headers: dict | None = None, retries: int = 4, timeout: int = 300):
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, **(headers or {})})
            return urllib.request.urlopen(req, timeout=timeout)
        except Exception as exc:  # noqa: BLE001 - network errors of any kind are retried
            if attempt == retries:
                raise DownloadError(
                    f"Could not download {url}: {exc}. If this is a certificate error, set SSL_CERT_FILE "
                    "to your system CA bundle (e.g. /etc/ssl/certs/ca-bundle.crt)."
                ) from exc
            time.sleep(5 * attempt)
    raise AssertionError("unreachable")


def _range(url: str, start: int, end: int) -> bytes:
    with _request(url, {"Range": f"bytes={start}-{end}"}) as resp:
        data = resp.read()
    if len(data) != end - start + 1:
        raise DownloadError(f"{url}: server ignored the byte-range request")
    return data


# ------------------------------------------------------------ HMM files ---
def iter_hmm_records(lines: Iterable[str]) -> Iterator[tuple[str, str]]:
    """Yield ``(accession_without_version, record_text)`` from a HMMER3 text library."""
    buf: list[str] = []
    acc = ""
    for line in lines:
        buf.append(line)
        if line.startswith("ACC "):
            acc = line.split()[1]
        elif line.startswith("//"):
            yield acc.split(".")[0], "".join(buf)
            buf, acc = [], ""


def _keep(records: Iterable[tuple[str, str]], wanted: set[str], out: Path) -> dict[str, str]:
    """Write wanted records to ``out``; returns {accession: full accession with version}."""
    found = {}
    with open(out, "w") as fh:  # _existing() only reuses a library that contains every wanted model
        for acc, text in records:
            if acc in wanted and acc not in found:
                fh.write(text)
                full = next(line.split()[1] for line in text.splitlines() if line.startswith("ACC "))
                found[acc] = full
    return found


def _existing(out: Path, source: str, log: Log) -> dict[str, str] | None:
    """Reuse a library from an earlier (e.g. interrupted) run if it already has every model."""
    if not out.is_file():
        return None
    with open(out) as fh:
        found = {acc: next(ln.split()[1] for ln in text.splitlines() if ln.startswith("ACC ")) for acc, text in iter_hmm_records(fh)}
    if required_accessions(source) <= set(found):
        log(f"{source}: reusing existing {out}")
        return found
    return None


def fetch_pfam(out: Path, log: Log, source: Path | None = None) -> dict[str, str]:
    wanted = required_accessions("pfam")
    if (found := _existing(out, "pfam", log)) is not None:
        return found
    if source is None:
        log(f"Pfam 33.1: streaming {PFAM_URL} (~274 MB)")
        with _request(PFAM_URL) as resp, gzip.open(resp, "rt") as text:
            found = _keep(iter_hmm_records(text), wanted, out)
    else:
        log(f"Pfam: reading {source}")
        with open(source) as text:
            found = _keep(iter_hmm_records(text), wanted, out)
    wrong = {a: v for a, v in found.items() if a in GTDB_PFAM_VERSIONS and GTDB_PFAM_VERSIONS[a] != v}
    if wrong:
        log(f"warning: Pfam model versions differ from GTDB-Tk's: {wrong}")
    return found


def fetch_tigrfam(out: Path, log: Log, source: Path | None = None) -> dict[str, str]:
    wanted = required_accessions("tigrfam")
    if (found := _existing(out, "tigrfam", log)) is not None:
        return found
    if source is not None:
        log(f"TIGRFAM: reading {source}")
        with open(source) as text:
            return _keep(iter_hmm_records(text), wanted, out)
    log(f"TIGRFAM 15.0: streaming {TIGRFAM_URL} (~112 MB)")

    def records(tar: tarfile.TarFile) -> Iterator[tuple[str, str]]:
        for member in tar:
            if member.isfile() and member.name.upper().endswith(".HMM"):
                # members of a streamed tar are not seekable: read each (small) model file whole
                text = tar.extractfile(member).read().decode("ascii", errors="replace")
                yield from iter_hmm_records(text.splitlines(keepends=True))

    with _request(TIGRFAM_URL) as resp, tarfile.open(fileobj=resp, mode="r|gz") as tar:
        return _keep(records(tar), wanted, out)


# ------------------------------------------------- COG27 (Moody et al.) ---
def _zip_members(url: str) -> dict[str, tuple[int, int, int]]:
    """Central directory of a remote zip: {name: (local header offset, compressed size, method)}."""
    with _request(url, {"Range": "bytes=0-0"}) as resp:
        size = int(resp.headers["Content-Range"].split("/")[1])
    tail = _range(url, max(0, size - 70_000), size - 1)
    i = tail.rfind(b"PK\x05\x06")
    if i < 0:
        raise DownloadError(f"{url}: zip end-of-central-directory not found")
    _, _, _, _, n, cd_size, cd_off = struct.unpack("<IHHHHII", tail[i : i + 20])
    if 0xFFFFFFFF in (cd_size, cd_off) or n == 0xFFFF:  # zip64
        j = tail.rfind(b"PK\x06\x06")
        cd_size, cd_off = struct.unpack("<QQ", tail[j + 40 : j + 56])
    cd = _range(url, cd_off, cd_off + cd_size - 1)
    members, p = {}, 0
    while cd[p : p + 4] == b"PK\x01\x02":
        method, = struct.unpack("<H", cd[p + 10 : p + 12])
        csize, = struct.unpack("<I", cd[p + 20 : p + 24])
        nlen, elen, clen = struct.unpack("<HHH", cd[p + 28 : p + 34])
        offset, = struct.unpack("<I", cd[p + 42 : p + 46])
        name = cd[p + 46 : p + 46 + nlen].decode("utf-8", "replace")
        if 0xFFFFFFFF in (csize, offset):  # zip64 extra field: sizes then offset
            extra = cd[p + 46 + nlen : p + 46 + nlen + elen]
            k = 0
            while k < len(extra):
                tag, ln = struct.unpack("<HH", extra[k : k + 4])
                if tag == 1:
                    vals = list(struct.unpack(f"<{ln // 8}Q", extra[k + 4 : k + 4 + ln]))
                    usize = cd[p + 24 : p + 28]
                    if usize == b"\xff\xff\xff\xff":
                        vals.pop(0)
                    if csize == 0xFFFFFFFF:
                        csize = vals.pop(0)
                    if offset == 0xFFFFFFFF:
                        offset = vals.pop(0)
                k += 4 + ln
        members[name] = (offset, csize, method)
        p += 46 + nlen + elen + clen
    return members


def _zip_read(url: str, offset: int, csize: int, method: int) -> bytes:
    header = _range(url, offset, offset + 29)
    nlen, elen = struct.unpack("<HH", header[26:30])
    start = offset + 30 + nlen + elen
    data = _range(url, start, start + csize - 1)
    if method == 0:
        return data
    if method == 8:
        return zlib.decompress(data, -15)
    raise DownloadError(f"unsupported zip compression method {method}")


def fetch_cog27(out: Path, log: Log, threads: int = 4) -> dict[str, str]:
    for tool in ("mafft", "hmmbuild"):
        if shutil.which(tool) is None:
            raise DownloadError(f"'{tool}' is needed to build the COG27 profiles but was not found on PATH")
    if (found := _existing(out, "cog27", log)) is not None:
        return found
    cogs = [m.id for m in MARKER_SETS["cog27"]]
    log(f"COG27: reading the curated sequences of Moody et al. (2022) from {MOODY_URL}")
    members = _zip_members(MOODY_URL)
    wanted = {name: cog for name in members for cog in cogs if name.startswith(MOODY_DIR) and name.endswith(f"_{cog}.faa")}
    if sorted(wanted.values()) != sorted(cogs):
        raise DownloadError(f"figshare archive does not contain all 27 marker files (found {len(wanted)})")
    found = {}
    with tempfile.TemporaryDirectory(prefix="genodist_cog27_") as tmp, open(out, "w") as lib:
        for name, cog in sorted(wanted.items(), key=lambda kv: kv[1]):
            faa = Path(tmp) / f"{cog}.faa"
            faa.write_bytes(_zip_read(MOODY_URL, *members[name]))
            aln = Path(tmp) / f"{cog}.afa"
            with open(aln, "w") as fh:
                subprocess.run(["mafft", "--auto", "--thread", str(threads), "--quiet", str(faa)], stdout=fh, check=True)
            hmm = Path(tmp) / f"{cog}.hmm"
            subprocess.run(
                ["hmmbuild", "--amino", "--cpu", str(threads), "-n", cog, str(hmm), str(aln)],
                stdout=subprocess.DEVNULL, check=True,
            )  # fmt: skip
            # hmmbuild writes no ACC line; add one so all libraries are indexed the same way
            text = hmm.read_text().replace(f"NAME  {cog}\n", f"NAME  {cog}\nACC   {cog}\n", 1)
            lib.write(text)
            found[cog] = cog
            log(f"  built {cog} from {sum(1 for line in faa.read_text().splitlines() if line.startswith('>'))} sequences")
    return found


# ----------------------------------------------------------------- main ---
def build_marker_db(out_dir: Path, log: Log, gtdbtk_dir: Path | None = None, threads: int = 4) -> dict:
    """Create the marker database in ``out_dir``; returns the manifest."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pfam_src = tigr_src = None
    if gtdbtk_dir is not None:
        tigr_src = gtdbtk_dir / "markers" / "tigrfam" / "tigrfam.hmm"
        pfam_src = gtdbtk_dir / "markers" / "pfam" / "Pfam-A.hmm"
        for p in (tigr_src, pfam_src):
            if not p.is_file():
                raise DownloadError(f"{p} not found: is {gtdbtk_dir} a GTDB-Tk data directory (GTDBTK_DATA_PATH)?")
    found = {
        "pfam": fetch_pfam(out_dir / "pfam.hmm", log, pfam_src),
        "tigrfam": fetch_tigrfam(out_dir / "tigrfam.hmm", log, tigr_src),
        "cog27": fetch_cog27(out_dir / "cog27.hmm", log, threads),
    }
    missing = {src: sorted(required_accessions(src) - set(acc)) for src, acc in found.items()}
    manifest = {
        "genodist_version": __version__,
        "created": date.today().isoformat(),
        "sources": {
            "pfam": str(pfam_src) if pfam_src else PFAM_URL,
            "tigrfam": str(tigr_src) if tigr_src else TIGRFAM_URL,
            "cog27": MOODY_URL,
        },
        "models": {src: dict(sorted(acc.items())) for src, acc in found.items()},
        "missing": {src: m for src, m in missing.items() if m},
        "marker_sets": {name: [m.id for m in markers] for name, markers in MARKER_SETS.items()},
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    if manifest["missing"]:
        raise DownloadError(f"models not found: {manifest['missing']}")
    return manifest
