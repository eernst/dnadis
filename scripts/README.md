# Developer scripts

These scripts support development and CI, not the main `dnadis` pipeline.

- **`update_readme_conda_versions.py`** — invoked by the scheduled CI workflow
  (`.github/workflows/ci-scheduled.yml`) to refresh the "Latest tested conda
  package versions" block in `README.md` based on a `conda list` snapshot.
- **`update_readme_python.py`** — companion to the above; updates the latest
  tested Python version reported in `README.md`.
- **`bundle_single_file.py`** — experimental utility that concatenates the
  `dnadis` package into a single script for environments that cannot install a
  proper Python package.
- **`bundle_results.py`** — end-user utility that packs selected outputs of a
  dnadis output folder into one tarball, preserving the per-assembly
  subdirectories so the comparison report's links still resolve.
  `--include` takes a comma-separated list of result types: `reports-html`
  (default), `reports-pdf`, `reports-tsv`, `fasta`, `agp`, `bed`, `gff3`, or `all`.
  For example, to keep a run's reports, tables and sequences before rerunning
  into the same folder:
  `python scripts/bundle_results.py OUTPUT_DIR --include reports-html,reports-tsv,fasta,agp`.
  - **Which files:** HTML reports are taken at any depth. Other files are taken
    from the top level, and from each subdirectory only those named after it
    (`NAME/NAME.*`).
  - **Symlinks:** relative symlinks such as per-subgenome FASTAs are kept as
    links, and their targets are added.
  - **Compression:** an archive with FASTAs is a plain `.tar`, since the FASTAs
    are already compressed; otherwise it is `.tar.gz`.
  - **`--tsv`:** same as adding `reports-tsv`.

The top-level `refresh_reports.py` is a separate developer utility for
re-rendering HTML reports from updated R/Rmd templates; see its `--help` output
and `docs/output_formats.md` for usage.
