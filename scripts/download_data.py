"""Download the Quantum Design FusionScope hackathon package and unpack it.

The organizers publish one Dropbox folder holding four zip archives. This
script fetches that folder as a single zip, checks every inner archive against
``data/checksums/archives.sha256``, and unpacks each archive under ``data/raw/``
for a full recompute. The SEM, AFM, EDS, and comparative height frames the
workbench shows are already stored in ``data/workbench``.

    python scripts/download_data.py              # download (~846 MB) and unpack
    python scripts/download_data.py --zip PATH   # reuse a folder zip you already have
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import urllib.request
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DROPBOX_URL = (
    "https://www.dropbox.com/scl/fo/6orwbrak4x9rzu7ra9oow/AO_6vu6x-vV7Pq35u73GOyw"
    "?rlkey=rp8pf744c1x9i0fmv44z8eymk&st=3j72kxb2&dl=1"
)
CHECKSUMS = REPO / "data" / "checksums" / "archives.sha256"


def sha256_file(path: Path, chunk: int = 1 << 22) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(chunk):
            digest.update(block)
    return digest.hexdigest()


def expected_archives() -> dict[str, str]:
    table = {}
    for line in CHECKSUMS.read_text().splitlines():
        if line.strip():
            digest, name = line.split(maxsplit=1)
            table[name.strip()] = digest
    return table


def download(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url[:60]}... -> {dest}")
    with urllib.request.urlopen(url) as response, open(dest, "wb") as out:
        total = int(response.headers.get("Content-Length") or 0)
        done = 0
        while block := response.read(1 << 22):
            out.write(block)
            done += len(block)
            if total:
                print(f"\r  {done / 1e6:7.1f} / {total / 1e6:.1f} MB", end="", flush=True)
    print()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--zip", type=Path, help="existing Dropbox folder zip to reuse")
    parser.add_argument("--data-dir", type=Path, default=REPO / "data")
    parser.add_argument("--keep-archives", action="store_true", help="keep data/archives/*.zip after unpacking")
    args = parser.parse_args(argv)

    archives_dir = args.data_dir / "archives"
    raw_dir = args.data_dir / "raw"
    folder_zip = args.zip or (args.data_dir / "archives" / "qd_dropbox_folder.zip")
    if not folder_zip.exists():
        download(DROPBOX_URL, folder_zip)

    expected = expected_archives()
    archives_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(folder_zip) as outer:
        for info in outer.infolist():
            name = Path(info.filename).name
            if name in expected and not (archives_dir / name).exists():
                with outer.open(info) as src, open(archives_dir / name, "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 22)

    failures = 0
    for name, digest in expected.items():
        path = archives_dir / name
        if not path.exists():
            print(f"MISSING  {name}")
            failures += 1
            continue
        actual = sha256_file(path)
        ok = actual == digest
        failures += not ok
        print(f"{'OK      ' if ok else 'MISMATCH'} {name}")
        if not ok:
            continue
        target = raw_dir / path.stem
        if target.exists():
            continue
        target.mkdir(parents=True)
        with zipfile.ZipFile(path) as inner:
            inner.extractall(target)
        print(f"         unpacked -> {target.relative_to(args.data_dir.parent) if target.is_relative_to(args.data_dir.parent) else target}")

    if not args.keep_archives and failures == 0:
        for name in expected:
            (archives_dir / name).unlink(missing_ok=True)
        if args.zip is None:
            folder_zip.unlink(missing_ok=True)
    if failures:
        print(f"{failures} archive(s) failed the SHA-256 check", file=sys.stderr)
        return 1
    print(f"Data ready under {raw_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
