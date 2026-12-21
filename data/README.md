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
committing. The downloader tries each source twice with a 30-second timeout:
the Zenodo mirror first, the SPARC GitHub archive second, and the HTTPS SPARC
website third. The GitHub archive
is pinned to commit `4f9e2396b709bd3a2778561fd147fa04148dc4c4`; it includes
one malformed NGC0891 row, which is replaced from a separately pinned copy
only after its SHA-256 matches
`646e25cf1943a57f5a3da9d86126298bd5d38419f62a70664e2b7f7bb3247a34`.
CI adds extracted files to any checked-in data but does not commit downloaded
inputs. CI caches the `.dat` files and downloads the archive when the cache
does not contain exactly 175 files. Download or extraction errors fail the
workflow rather than generating synthetic CI results.

Generated numerical summaries belong in `results/`, not here. Track C
automatically reads `data/sparc/*.dat` when present and falls back to
synthetic profiles when no files are present. Routine CI requires the full
175-galaxy SPARC sample; global fits run only when manually requested.

The optional ripple-control study additionally requires the SPARC 2016
galaxy sample table with distance and inclination uncertainties. One pinned
public mirror of the table can be retrieved with:

```sh
gh api 'repos/rhovision-org/quantum-logical-framework/contents/sparc/SPARC_Lelli2016c.mrt?ref=7aeace8e4c1dcc3790c864d67401638c22e2e9e2' \
  -H 'Accept: application/vnd.github.raw+json' > SPARC_Lelli2016c.mrt
```

The table used for the checked-in study has SHA-256
`5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243`.
The 175 rotation-curve files were taken from
`Cisneros-Galaxy/RCFM` commit `4f9e2396b709bd3a2778561fd147fa04148dc4c4`,
`data/Sparc/Rotmod_LTG/`. That mirror joins NGC0891's first row to a comment,
so the study used the correctly formatted NGC0891 file from
`villano-lab/galactic-spin-W1` commit `9766f0a3215c1609bd8c3233ee32f0a8550d4b0a`,
`binder/data/sparc/NGC0891_rotmod.dat`; its SHA-256 is
`646e25cf1943a57f5a3da9d86126298bd5d38419f62a70664e2b7f7bb3247a34`.
The 175-file catalog fingerprint is
`d5c78dd01759d095750ea9d8eca3d34f13b96609ff16a8a1ba6a51419a69b10d`,
computed as SHA-256 over sorted `(UTF-8 filename, NUL, raw bytes, NUL)` pairs.
These mirrors are convenience copies of the public SPARC data, not independent
validation samples. Verify their usage terms and provenance before reuse.
