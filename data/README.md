# Observational data

This directory contains observational data used by the analyses:

* `track_a_ligo/`: GWOSC HDF5 strain files used by Track A analyses.
* `track_b_detectors/`: public direct-detection recoil datasets for Track B.
* `sparc/`: public SPARC Rotmod `.dat` rotation-curve files for Track C.

Small public SPARC `.dat` files may be checked in: keep their combined size
below 1 MB so the same input is available when downloads fail. Do not commit large
or binary datasets such as GWOSC HDF5 files or downloaded ZIP archives.
The repository's `.gitignore` excludes common raw binary formats, but not
every possible large format: check `git status` before committing. Record
the source, version, license or usage terms, download method, and any
preprocessing needed for reproducibility when using a dataset.

To download the public [SPARC Rotmod archive](https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1)
and select 20 deterministically spaced filenames, run from the repository root:

```sh
python3 scripts/fetch_sparc.py --subset 20
```

Omit `--subset` to extract all `.dat` files. The filename-spaced subset is
reproducible, not a statistically representative sample. The script does
not remove existing files; use a clean `data/sparc/` directory when an exact
subset is required, and review the files and applicable usage terms before
committing. The downloader tries the Zenodo mirror first and the SPARC
website second. CI adds the extracted files to any checked-in data but does
not commit the downloaded inputs. Download or extraction errors fail the
workflow rather than generating synthetic CI results.

Generated numerical summaries belong in `results/`, not here. Track C
automatically reads `data/sparc/*.dat` when present and falls back to
synthetic profiles when no files are present. CI runs both independent and
global fits, so a checked-in SPARC dataset must contain at least two galaxies.
