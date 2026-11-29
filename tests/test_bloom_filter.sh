#!/usr/bin/env bash
# Regression test for --bloom (Bloom filter singleton pre-filter).
#
# --bloom keeps the exact count of every k-mer seen at least twice and drops
# k-mers seen once, so with coverage thresholds >= 2 it must not change any
# output. On simulated reads with sequencing errors (many singleton k-mers):
#   1. VCFs and corrected FASTAs equal a run without --bloom, also with an
#      undersized filter (high false-positive rate) and with gzipped input.
#   2. The histogram equals the baseline from coverage 2 up; coverage 1 is 0.
#   3. -k above the 64-bit packing limit and an out-of-range --bloom-bits
#      are rejected.
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/progenfixer-bloom.XXXXXX")"
trap 'rm -rf "$tmpdir"' EXIT

if ! command -v python3 >/dev/null 2>&1; then
    echo "python3 is required for the Bloom filter test" >&2
    exit 1
fi

make -C "$repo_root" >/dev/null
pgf="$repo_root/ProGenFixer"
cd "$tmpdir"
python3 "$repo_root/tests/repeat_benchmark/simulate.py" bench \
    --length 150000 --cov 40 --err 0.01 --seed 3 >/dev/null
gzip -c bench/reads_1.fq >bench/reads_1.fq.gz
gzip -c bench/reads_2.fq >bench/reads_2.fq.gz

fail=0
same_outputs() { # base other
    local f
    for f in iter1.vcf iter2.vcf iter1.fasta iter2.fasta; do
        if ! diff <(grep -v '^##ProGenFixerCommand' "$1.$f") \
                  <(grep -v '^##ProGenFixerCommand' "$2.$f") >/dev/null; then
            echo "FAIL $2: $f differs from the run without --bloom"
            fail=1
            return
        fi
    done
    echo "ok   $2: outputs identical to the run without --bloom"
}

run() { "$pgf" bench/ref.fa "$@" -n 2 --fix -t 2 >/dev/null 2>"${*: -1}.log"; }
run bench/reads_1.fq bench/reads_2.fq -o base
run bench/reads_1.fq bench/reads_2.fq --bloom -o bloom
run bench/reads_1.fq bench/reads_2.fq --bloom-bits 21 -o tiny
run bench/reads_1.fq.gz bench/reads_2.fq.gz --bloom -o gz

if [ "$(grep -vc '^#' base.iter1.vcf)" -lt 30 ]; then
    echo "FAIL baseline produced too few variant records"
    fail=1
fi
same_outputs base bloom
same_outputs base tiny
same_outputs base gz

if grep -q "Distinct k-mers seen at least twice" bloom.log; then
    echo "ok   --bloom ran two counting passes"
else
    echo "FAIL --bloom did not report its second pass"
    fail=1
fi
if [ "$(head -1 bloom.histo)" = "$(printf '1\t0')" ] &&
   [ "$(head -1 base.histo | cut -f2)" -gt 0 ] &&
   diff <(tail -n +2 base.histo) <(tail -n +2 bloom.histo) >/dev/null; then
    echo "ok   histogram: singletons dropped, coverage >= 2 unchanged"
else
    echo "FAIL histogram differs from the baseline"
    fail=1
fi

if "$pgf" bench/ref.fa bench/reads_1.fq -o bad -k 32 >/dev/null 2>&1; then
    echo "FAIL -k 32 was accepted"
    fail=1
else
    echo "ok   -k 32 is rejected"
fi
if "$pgf" bench/ref.fa bench/reads_1.fq -o bad --bloom-bits 20 >/dev/null 2>&1; then
    echo "FAIL --bloom-bits 20 was accepted"
    fail=1
else
    echo "ok   --bloom-bits 20 is rejected"
fi

if [ "$fail" -ne 0 ]; then
    echo "Bloom filter regression FAILED" >&2
    exit 1
fi
echo "Bloom filter regression passed"
