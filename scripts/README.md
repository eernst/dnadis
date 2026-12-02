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
  - **Symlinks:** a relative symlink that stays inside the output folder, such
    as a per-subgenome FASTA, is kept as a link, and what it points to is added.
    Any other symlink is stored as the file it points to. A broken symlink is
    stored as it is, with a warning.
  - **Format:** the `-o` name sets it (`.tar`, `.tar.gz`, `.tar.bz2` or
    `.tar.xz`). The default name is `<OUTPUT_DIR>.<types>.tar.gz`, or `.tar`
    when most of the selected bytes are already compressed, as with bgzipped
    FASTAs.
  - **Safety:** an existing archive is replaced only with `--force`. The archive
    is written under a temporary name and renamed when complete.
  - **`--dry-run`:** lists the files and their total size without writing.
  - **`--tsv`:** same as adding `reports-tsv`.

The top-level `refresh_reports.py` is a separate developer utility for
re-rendering HTML reports from updated R/Rmd templates; see its `--help` output
and `docs/output_formats.md` for usage.
