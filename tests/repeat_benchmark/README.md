# Repeat-region benchmark

A deterministic, simulated benchmark for variants in repeat regions.
`tests/test_repeat_resolution.sh` runs a small instance of it as part of
`make test`.

## Generate

```bash
python3 tests/repeat_benchmark/simulate.py OUTDIR [--length 200000] [--cov 40] [--err 0.002] [--seed N]
```

`OUTDIR` receives `ref.fa` (the reference given to ProGenFixer), `truth.fa`
(the genome the reads come from), paired reads `reads_1.fq` / `reads_2.fq`
(150 bp, 400 bp fragments), `truth.tsv` (expected differences with a
category) and `repeats.tsv` (repeat-copy coordinates).

The genome contains:

| Element | Copies | Purpose |
| --- | --- | --- |
| Family A, 3 kb, identical | 5 (mixed strands) | rRNA-operon-like |
| Family B, 1.3 kb, identical | 3 (mixed strands) | IS-element-like |
| Family C, 1.2 kb, 1.5% diverged | 2 | paralogs |
| Family S, 120 bp, identical | 4 | repeat shorter than a read |
| Tandem arrays (units of 5-13 bp, 75-88 bp long) | 4 | arrays longer than k |
| Homopolymers (7-10 bp) | 4 | |

`truth.tsv` categories:

| Category | Meaning |
| --- | --- |
| `unique_snp`, `unique_indel` | Controls in single-copy sequence |
| `rep1_snp`, `rep1_indel` | Sample variant in one copy of an identical repeat |
| `repm_snp` | Sample variant in 2 of 3 or 2 of 5 copies |
| `repall_snp` | Sample variant in every copy |
| `repdiv_snp` | Sample variant in one diverged paralog |
| `repshort_snp` | Sample variant in one copy of the 120 bp repeat |
| `referr_snp`, `referr_indel` | Error in one reference copy; reads carry the shared allele |
| `tandem_exp`, `tandem_con` | One unit added to / removed from a tandem array |
| `homopolymer_ins`, `homopolymer_del` | One base added to / removed from a homopolymer |

## Evaluate

```bash
./ProGenFixer OUTDIR/ref.fa OUTDIR/reads_1.fq OUTDIR/reads_2.fq -o OUTDIR/pgf -n 1
python3 tests/repeat_benchmark/evaluate.py OUTDIR OUTDIR/pgf.iter1.vcf
```

Calls and truth are normalised (trimmed and left-aligned) against `ref.fa`
and matched exactly. PASS records that match no truth variant are false
positives. Records with another FILTER (`RepeatAmbiguous`) are counted
separately as "flagged". With `--fasta CORRECTED.fa` the corrected genome is
also aligned to `truth.fa` with minimap2 and the remaining differences are
attributed to truth variants or counted as introduced errors.

Running ProGenFixer with `truth.fa` as the reference is a null test: every
PASS record is a false positive.

## Reference results

Seed 20261129, 200 kb, 40x, 0.2% error, `-n 1`:

| Category | Truth | v1.1.0 | Repeat-aware |
| --- | --- | --- | --- |
| unique SNP / indel | 30 / 10 | 30 / 10 | 30 / 10 |
| single-copy repeat SNP | 10 | 1 | 6 (+4 flagged) |
| single-copy repeat indel | 3 | 0 | 1 (+2 flagged) |
| 2-of-n copies | 4 | 0 | 1 (+3 flagged) |
| all copies | 5 | 5 | 5 |
| diverged paralog | 2 | 2 | 2 |
| short repeat | 2 | 0 | 2 |
| reference error in one copy | 4 | 4 | 4 |
| tandem expansion / contraction | 2 / 2 | 0 / 0 | 2 / 2 |
| homopolymer ins / del | 2 / 2 | 2 / 2 | 2 / 2 |
| **total** | **78** | **56** | **69** |
| false PASS records | | 0 | 0 |

The flagged variants lie more than a fragment length inside an identical
repeat, where short reads carry no information about which copy they came
from.
