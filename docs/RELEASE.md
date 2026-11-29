# Release Guide

This repository uses a branch to PR to merge workflow for release changes.
Keep commit messages, PR text, and merge messages in English.

## Pre-Release Checklist

1. Create a release branch, for example:

   ```bash
   git switch -c codex/release-v1.1.0
   ```

2. Confirm the version displayed by the program:

   ```bash
   make clean all
   ./ProGenFixer --help
   ```

3. Run the full test suite and the bundled case example:

   ```bash
   make test
   bash examples/minimal/run_example.sh
   ```

4. Update `CHANGELOG.md`, `README.md`, and release notes as needed.

5. Open a PR, review it, and merge it into `main`.

## Publish a GitHub Release

After the release PR is merged:

```bash
git switch main
git pull --ff-only
git tag -a v1.1.0 -m "Release v1.1.0"
git push origin v1.1.0
```

Pushing a `v*` tag triggers `.github/workflows/release.yml`. The workflow
builds Linux and macOS archives, attaches SHA-256 checksum files, and creates a
GitHub Release for the tag.

## Manual Binary Build

Users who cannot use the release archives can build and install locally:

```bash
make clean all
make install PREFIX="$HOME/.local"
```

Then ensure `$HOME/.local/bin` is on `PATH`.
