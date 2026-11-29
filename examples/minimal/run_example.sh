#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
outdir="${OUTDIR:-examples/minimal/output}"

cd "$repo_root"
make >/dev/null

rm -rf "$outdir"
mkdir -p "$outdir"

out_prefix="$outdir/progenfixer_example"

./ProGenFixer \
    -k 3 -c 3 -a 5 -n 1 --fix \
    -o "$out_prefix" \
    examples/minimal/ref.fa \
    examples/minimal/reads.fa \
    >"$out_prefix.stdout.log" \
    2>"$out_prefix.stderr.log"

grep -v '^##' "$out_prefix.iter1.vcf" >"$outdir/observed_variants.tsv"

diff -u examples/minimal/expected/variants.tsv "$outdir/observed_variants.tsv"
diff -u examples/minimal/expected/progenfixer_example.iter1.fasta "$out_prefix.iter1.fasta"
diff -u examples/minimal/expected/progenfixer_example.iter1.novel.tsv "$out_prefix.iter1.novel.tsv"
diff -u examples/minimal/expected/progenfixer_example.iter1.contamination.tsv "$out_prefix.iter1.contamination.tsv"

printf 'Example run completed successfully. Outputs are in %s\n' "$outdir"
printf 'Expected variant: ref:3 A>AGG, VARTYPE=INS, SOURCE=BACKFILL\n'
