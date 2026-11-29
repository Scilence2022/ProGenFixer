#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/progenfixer-example.XXXXXX")"
trap 'rm -rf "$tmpdir"' EXIT

OUTDIR="$tmpdir/output" bash "$repo_root/examples/minimal/run_example.sh" >/dev/null

echo "example dataset regression passed"
