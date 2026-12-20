#!/usr/bin/env python3
"""Download public SPARC Rotmod files for offline Track C analyses."""

import argparse
from io import BytesIO
from pathlib import Path, PurePosixPath
import sys
from urllib.error import URLError
from urllib.request import Request, urlopen
from zipfile import ZipFile

ARCHIVE_URL = "https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1"
FALLBACK_URL = "http://astroweb.case.edu/SPARC/Rotmod_LTG.zip"
USER_AGENT = "FTF-BH-SPARC-fetcher/1.0"
OUTPUT_DIR = Path(__file__).resolve().parents[1] / "data" / "sparc"


def extract_rotmod(archive_bytes, output_dir, subset=None):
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
    for url in (ARCHIVE_URL, FALLBACK_URL):
        try:
            request = Request(url, headers={"User-Agent": USER_AGENT})
            with urlopen(request, timeout=60) as response:
                archive_bytes = response.read()
            break
        except (URLError, TimeoutError, ConnectionError) as error:
            print(f"SPARC download failed from {url}: {error}", file=sys.stderr)
    else:
        raise SystemExit(75)
    names = extract_rotmod(archive_bytes, OUTPUT_DIR, args.subset)
    print(f"Extracted {len(names)} SPARC files to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
