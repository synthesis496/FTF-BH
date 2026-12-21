#!/usr/bin/env python3
"""Download public SPARC Rotmod files for offline Track C analyses."""

import argparse
import hashlib
import time
from io import BytesIO
from pathlib import Path, PurePosixPath
import sys
from urllib.error import URLError
from urllib.request import Request, urlopen
from zipfile import BadZipFile, ZipFile

ARCHIVE_URL = "https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1"
GITHUB_MIRROR_URL = (
    "https://github.com/Cisneros-Galaxy/RCFM/archive/"
    "4f9e2396b709bd3a2778561fd147fa04148dc4c4.zip"
)
GITHUB_MIRROR_PREFIX = "data/Sparc/Rotmod_LTG/"
GITHUB_CORRECTION_URL = (
    "https://raw.githubusercontent.com/villano-lab/galactic-spin-W1/"
    "9766f0a3215c1609bd8c3233ee32f0a8550d4b0a/"
    "binder/data/sparc/NGC0891_rotmod.dat"
)
GITHUB_CORRECTION_SHA256 = "646e25cf1943a57f5a3da9d86126298bd5d38419f62a70664e2b7f7bb3247a34"
FALLBACK_URL = "https://astroweb.case.edu/SPARC/Rotmod_LTG.zip"
DOWNLOAD_TIMEOUT = 30
DOWNLOAD_ATTEMPTS = 2
USER_AGENT = "FTF-BH-SPARC-fetcher/1.0"
OUTPUT_DIR = Path(__file__).resolve().parents[1] / "data" / "sparc"


def extract_rotmod(archive_bytes, output_dir, subset=None, member_prefix=None):
    """Extract sorted .dat files, optionally selecting evenly spaced names."""
    if subset is not None and subset < 1:
        raise ValueError("subset must be a positive integer")
    with ZipFile(BytesIO(archive_bytes)) as archive:
        members = []
        seen = set()
        for info in archive.infolist():
            path = PurePosixPath(info.filename)
            if info.is_dir() or path.suffix.lower() != ".dat":
                continue
            if path.is_absolute() or ".." in path.parts or "\\" in info.filename:
                raise ValueError(f"unsafe archive member: {info.filename}")
            if member_prefix is not None and not info.filename.endswith(
                    member_prefix + path.name):
                continue
            name = path.stem + ".dat"
            if name.casefold() in seen:
                raise ValueError(f"duplicate archive filename: {name}")
            seen.add(name.casefold())
            members.append((name, info))
        members.sort(key=lambda member: member[0])
        if not members:
            raise ValueError("archive contains no .dat files")
        if subset is not None:
            if subset > len(members):
                raise ValueError(f"requested {subset} files; archive contains {len(members)}")
            if subset == 1:
                members = [members[len(members) // 2]]
            else:
                members = [members[i * (len(members) - 1) // (subset - 1)]
                           for i in range(subset)]
        files = [(name, archive.read(info)) for name, info in members]

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, content in files:
        (output_dir / name).write_bytes(content)
    return [name for name, _ in files]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--subset", type=int, help="number of evenly spaced filenames to select")
    args = parser.parse_args()
    if args.subset is not None and args.subset < 1:
        parser.error("--subset must be a positive integer")
    sources = (
        (ARCHIVE_URL, None),
        (GITHUB_MIRROR_URL, GITHUB_MIRROR_PREFIX),
        (FALLBACK_URL, None),
    )
    for url, member_prefix in sources:
        for attempt in range(1, DOWNLOAD_ATTEMPTS + 1):
            try:
                request = Request(url, headers={"User-Agent": USER_AGENT})
                with urlopen(request, timeout=DOWNLOAD_TIMEOUT) as response:
                    archive_bytes = response.read()
                names = extract_rotmod(
                    archive_bytes, OUTPUT_DIR, args.subset, member_prefix=member_prefix)
                if member_prefix is not None and (
                        args.subset is None or "NGC0891_rotmod.dat" in names):
                    correction_request = Request(
                        GITHUB_CORRECTION_URL, headers={"User-Agent": USER_AGENT})
                    with urlopen(correction_request, timeout=DOWNLOAD_TIMEOUT) as response:
                        correction = response.read()
                    if hashlib.sha256(correction).hexdigest() != GITHUB_CORRECTION_SHA256:
                        raise ValueError(
                            "GitHub mirror's NGC0891 correction checksum does not match")
                    (OUTPUT_DIR / "NGC0891_rotmod.dat").write_bytes(correction)
                print(f"Extracted {len(names)} SPARC files to {OUTPUT_DIR}")
                return
            except (URLError, TimeoutError, ConnectionError, OSError, ValueError,
                    BadZipFile) as error:
                print(f"SPARC download attempt {attempt}/{DOWNLOAD_ATTEMPTS} failed "
                      f"from {url}: {error}", file=sys.stderr)
                if attempt < DOWNLOAD_ATTEMPTS:
                    time.sleep(attempt)
    else:
        raise SystemExit(75)


if __name__ == "__main__":
    main()
