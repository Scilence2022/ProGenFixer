# Changelog

## v1.1.0 - 2026-07-08

- Added a runnable minimal example dataset with expected VCF, corrected FASTA,
  novel-path, and contamination outputs.
- Added guidance for interpreting ProGenFixer outputs and checking whether a
  run completed as expected.
- Added `make test`, `make install`, and `make uninstall` targets.
- Added an Apptainer definition for containerized execution.
- Added a tag-triggered GitHub Actions workflow for release binary archives.
- Centralized the program version string used by `--help` and VCF headers.
