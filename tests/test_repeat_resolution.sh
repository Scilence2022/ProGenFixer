#!/usr/bin/env bash
# Regression test for variant recovery in repeat regions.
#
# 1. hash64i() must invert hash64() for the default k=31 (back-fill
#    reconstructs NGS k-mers from their hashes; a broken inverse silently
#    disabled back-fill on real data).
# 2. On a simulated repeat-rich genome (identical multi-copy repeats, diverged
#    paralogs, a short repeat, tandem arrays, homopolymers) the variants that
#    can be placed must be called with no false PASS records, undecidable
#    copies must be flagged, and a run against the true genome must be silent.
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
tmpdir="$(mktemp -d "${TMPDIR:-/tmp}/progenfixer-repeat.XXXXXX")"
trap 'rm -rf "$tmpdir"' EXIT

if ! command -v python3 >/dev/null 2>&1; then
    echo "python3 is required for the repeat-resolution test" >&2
    exit 1
fi

# --- 1. hash inverse ---------------------------------------------------------
cat >"$tmpdir/hash_harness.c" <<C
#define main progenfixer_main
#include "$repo_root/ProGenFixer.c"
#undef main
int main(void)
{
    int ks[] = { 15, 21, 31, 32 };
    for (int t = 0; t < 4; t++) {
        int k = ks[t];
        uint64_t mask = k == 32 ? ~0ULL : (1ULL << (k * 2)) - 1;
        uint64_t x = 88172645463325252ULL;
        for (int i = 0; i < 100000; i++) {
            x ^= x << 13; x ^= x >> 7; x ^= x << 17;
            uint64_t y = x & mask;
            if (hash64i(hash64(y, mask), mask) != y) {
                fprintf(stderr, "hash64i does not invert hash64 for k=%d\n", k);
                return 1;
            }
        }
    }
    return 0;
}
C
cc -O1 -w -I"$repo_root" -o "$tmpdir/hash_harness" "$tmpdir/hash_harness.c" \
    "$repo_root/kthread.c" -lz -lm -lpthread
"$tmpdir/hash_harness"

# --- 2. simulated repeat benchmark ------------------------------------------
make -C "$repo_root" >/dev/null
bench="$tmpdir/bench"
python3 "$repo_root/tests/repeat_benchmark/simulate.py" "$bench" \
    --length 150000 --cov 40 --seed 7 >/dev/null

pgf="$repo_root/ProGenFixer"
( cd "$bench"
  "$pgf" ref.fa reads_1.fq reads_2.fq -o pe -n 1 >/dev/null 2>pe.log
  "$pgf" ref.fa reads_1.fq -o se -n 1 >/dev/null 2>se.log
  "$pgf" truth.fa reads_1.fq reads_2.fq -o null -n 1 >/dev/null 2>null.log
  "$pgf" ref.fa reads_1.fq reads_2.fq -o fix -n 2 --fix >/dev/null 2>fix.log )

for run in pe se; do
    python3 "$repo_root/tests/repeat_benchmark/evaluate.py" "$bench" \
        "$bench/$run.iter1.vcf" --json "$bench/$run.json" --quiet
done

python3 - "$bench" <<'PY'
import json, sys
bench = sys.argv[1]
pe = json.load(open(f"{bench}/pe.json"))
se = json.load(open(f"{bench}/se.json"))
c = pe["categories"]
def tp(cat): return c[cat]["tp"]
def flagged(d): return sum(v["flagged"] for v in d["categories"].values())
checks = [
    ("paired: no false PASS records", pe["fp"] == 0),
    ("paired: total recovered >= 64/78", pe["tp"] >= 64),
    ("paired: unique SNPs 30/30", tp("unique_snp") == 30),
    ("paired: single-copy repeat SNPs >= 5", tp("rep1_snp") >= 5),
    ("paired: short-repeat SNPs 2/2", tp("repshort_snp") == 2),
    ("paired: tandem length changes >= 2", tp("tandem_exp") + tp("tandem_con") >= 2),
    ("paired: reference errors in repeat copies 4/4", tp("referr_snp") + tp("referr_indel") == 4),
    ("paired: undecidable copies are flagged", flagged(pe) >= 5),
    ("single-end: no false PASS records", se["fp"] == 0),
    ("single-end: total recovered >= 58/78", se["tp"] >= 58),
]
null_pass = [l for l in open(f"{bench}/null.iter1.vcf")
             if not l.startswith("#") and l.split("\t")[6] == "PASS"]
checks.append(("null run (reference == truth) is silent", len(null_pass) == 0))
bad = [name for name, ok in checks if not ok]
for name, ok in checks:
    print(("ok   " if ok else "FAIL ") + name, file=sys.stderr)
if bad:
    print(json.dumps({k: v for k, v in pe.items() if k != "categories"}, indent=1), file=sys.stderr)
    sys.exit(1)
PY

grep -q "Repeat resolution (iter 1):" "$bench/pe.log"
grep -q "##FILTER=<ID=RepeatAmbiguous" "$bench/pe.iter1.vcf"
test -s "$bench/pe.iter1.repeats.tsv"
# Flagged records must not be applied by --fix: the corrected genome may only
# contain PASS changes, so applying iteration 1 must not fail on REF checks.
grep -q "Successfully wrote corrected genome" "$bench/fix.log"
if grep -q "REF mismatch" "$bench/fix.log"; then
    cat "$bench/fix.log" >&2
    exit 1
fi

echo "repeat resolution regression passed"
