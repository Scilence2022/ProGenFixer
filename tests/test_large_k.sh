#!/usr/bin/env bash
# Regression test for k-mers longer than 31 (128-bit k-mer build).
#
# 1. The 128-bit table hash is inverted exactly for every k in 1..63
#    (back-fill recovers NGS k-mers from it), and the first base of a k-mer
#    reaches the low hash bits that pick the partition and bucket.
# 2. The 128-bit code run at k <= 31 makes the same calls as the 64-bit code.
#    Back-fill bookkeeping (KMER_COV of back-fill records, event ids) follows
#    hash-table order and may differ.
# 3. k = 32, 41 and 63 run to completion on a simulated genome with no false
#    PASS records and reasonable recall; -k 64 is rejected.
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/progenfixer-largek.XXXXXX")"
trap 'rm -rf "$tmpdir"' EXIT

if ! command -v python3 >/dev/null 2>&1; then
    echo "python3 is required for the large-k test" >&2
    exit 1
fi

fail=0

# --- 1. 128-bit hash ----------------------------------------------------------
cat >"$tmpdir/hash128_harness.c" <<C
#define PGF_KMER_BITS 128
#define main progenfixer_main
#include "$repo_root/ProGenFixer.c"
#undef main
int main(void)
{
    uint64_t x = 88172645463325252ULL;
    for (int k = 1; k <= MAX_KMER_SIZE; k++) {
        km_t mask = km_mask(k);
        int low_dep = 0;
        for (int i = 0; i < 100000; i++) {
            km_t y = 0;
            for (int w = 0; w < 2; w++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; y = (y << 64) | x; }
            y &= mask;
            km_t h = km_hash(y, mask);
            if (h > mask || km_hash_inv(h, mask) != y) {
                fprintf(stderr, "km_hash_inv does not invert km_hash for k=%d\n", k);
                return 1;
            }
            if (k >= 22 && i < 1000) { // flip the first base
                km_t h2 = km_hash(y ^ ((km_t)1 << (2 * k - 1)), mask);
                if (((h2 ^ h) & (((km_t)1 << 44) - 1)) == 0) low_dep++;
            }
        }
        if (low_dep > 2) {
            fprintf(stderr, "k=%d: the first base does not reach the low hash bits\n", k);
            return 1;
        }
    }
    return 0;
}
C
cc -O1 -w -I"$repo_root" -o "$tmpdir/hash128_harness" "$tmpdir/hash128_harness.c" \
    "$repo_root/kthread.c" -lz -lm -lpthread
"$tmpdir/hash128_harness"
echo "ok   128-bit k-mer hash is invertible for k = 1..63"

# --- 2./3. runs ------------------------------------------------------------------
make -C "$repo_root" >/dev/null
pgf="$repo_root/ProGenFixer"
cc -O2 -w -DPGF_KMER_BITS=128 -o "$tmpdir/pgf128" "$repo_root/ProGenFixer.c" \
    "$repo_root/kthread.c" -lz -lm -lpthread
cd "$tmpdir"
python3 "$repo_root/tests/repeat_benchmark/simulate.py" bench \
    --length 150000 --cov 40 --seed 7 >/dev/null

calls() { grep -v '^#' "$1" | sed 's/KMER_COV=[0-9]*;//' | sort; }
same_fasta() { # an iteration with nothing to fix writes no FASTA
    if [ -e "$1" ] || [ -e "$2" ]; then cmp -s "$1" "$2"; fi
}

"$pgf" bench/ref.fa bench/reads_1.fq bench/reads_2.fq -o k31_64 -k 31 -n 2 --fix >/dev/null 2>&1
"$tmpdir/pgf128" bench/ref.fa bench/reads_1.fq bench/reads_2.fq -o k31_128 -k 31 -n 2 --fix >/dev/null 2>&1
if [ -s k31_64.iter1.fasta ] &&
   cmp -s <(calls k31_64.iter1.vcf) <(calls k31_128.iter1.vcf) &&
   cmp -s <(calls k31_64.iter2.vcf) <(calls k31_128.iter2.vcf) &&
   same_fasta k31_64.iter1.fasta k31_128.iter1.fasta &&
   same_fasta k31_64.iter2.fasta k31_128.iter2.fasta; then
    echo "ok   128-bit code at k=31: same calls and corrected genome as 64-bit"
else
    echo "FAIL 128-bit code at k=31 differs from the 64-bit code"
    fail=1
fi

for k in 32 41 63; do
    if ! "$pgf" bench/ref.fa bench/reads_1.fq bench/reads_2.fq -o "k$k" -k "$k" -n 1 \
            >/dev/null 2>"k$k.log"; then
        echo "FAIL k=$k: ProGenFixer exited with an error"
        tail -3 "k$k.log"
        fail=1
        continue
    fi
    python3 "$repo_root/tests/repeat_benchmark/evaluate.py" bench "k$k.iter1.vcf" >"k$k.eval"
    tp=$(awk '/^TOTAL/ {print $3}' "k$k.eval")
    fp=$(awk '/false positives \(PASS\)/ {print $4}' "k$k.eval")
    if [ "$fp" -eq 0 ] && [ "$tp" -ge 55 ]; then
        echo "ok   k=$k: $tp/78 recovered, no false PASS records"
    else
        echo "FAIL k=$k: $tp/78 recovered, $fp false PASS records"
        fail=1
    fi
done

if "$pgf" bench/ref.fa bench/reads_1.fq -o bad -k 64 >/dev/null 2>&1; then
    echo "FAIL -k 64 was accepted"
    fail=1
else
    echo "ok   -k 64 is rejected"
fi

if [ "$fail" -ne 0 ]; then
    echo "large-k regression FAILED" >&2
    exit 1
fi
echo "large-k regression passed"
