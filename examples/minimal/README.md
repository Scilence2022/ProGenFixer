# Minimal ProGenFixer Example

This directory contains a tiny deterministic case that users can run after
building ProGenFixer. The reference has one sequence:

```text
AAACCCGTA
```

All synthetic reads contain a known insertion relative to the reference:

```text
AAAGGCCCGTA
```

The genome is too short for the coverage-drop detector to open a region, so
the insertion is recovered by back-fill. (If half of the reads still matched
the reference, the insertion would be reported with `FILTER=RefSupported` and
not applied: in a haploid genome, reads supporting both alleles at a
single-copy locus point to a sequence duplicated in the sample, or to a mixed
sample.)

The example intentionally uses `-k 3` because the input is only 9-11 bp long.
For real prokaryotic genomes, start with the default `-k 31` and adjust
coverage thresholds from the k-mer histogram.

## Run

From the repository root:

```bash
bash examples/minimal/run_example.sh
```

The script builds `./ProGenFixer`, writes results to
`examples/minimal/output/`, and checks the observed outputs against the files
in `examples/minimal/expected/`.

## Expected Result

The first iteration should emit one insertion in
`examples/minimal/output/progenfixer_example.iter1.vcf`:

```text
ref	3	.	A	AGG	.	PASS	KMER_COV=5;VARTYPE=INS;SOURCE=BACKFILL
```

With `--fix`, the corrected FASTA should be:

```text
>ref
AAAGGCCCGTA
```

The back-fill summary in stderr should report:

```text
Back-fill (iter 1): unique-NGS=3, novel=1, contamination=0, vcf-emitted=1
```

The main output files are:

| File | Expected content |
| --- | --- |
| `progenfixer_example.histo` | K-mer coverage histogram for the input reads. |
| `progenfixer_example.iter1.vcf` | One insertion at `ref:3` with `SOURCE=BACKFILL`. |
| `progenfixer_example.iter1.fasta` | Corrected sequence `AAAGGCCCGTA`. |
| `progenfixer_example.iter1.novel.tsv` | One anchored novel path between `AAA` and `CCC`. |
| `progenfixer_example.iter1.contamination.tsv` | Header only; no unanchored unique k-mers are expected. |
