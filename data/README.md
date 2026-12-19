# Observational data

This directory is reserved for local copies of future observational datasets:

* `track_a_ligo/`: GWOSC HDF5 strain files used by Track A analyses.
* `track_b_detectors/`: public direct-detection recoil datasets for Track B.
* `track_c_galaxies/`: SPARC/JWST galaxy rotation-curve catalogs for Track C.

These subdirectories are created locally when needed; no datasets are
distributed here. Do not commit raw or large datasets. The repository's
`.gitignore` excludes common raw binary formats, but it does not exclude
every possible format, such as CSV or text: check `git status` before
committing. Record the source, version, license, download method, and any
preprocessing needed for reproducibility when using a dataset.

Generated numerical summaries belong in `results/`, not here. Existing
scripts accept their documented data paths and do not automatically read
from these directories.
