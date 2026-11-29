# Expected Results Guide

This guide explains how to inspect ProGenFixer outputs after a run. It is
intended for users who want to confirm that the program behaved as expected
before using the corrected genome in downstream analysis.

## Recommended First Check

Run the bundled example:

```bash
bash examples/minimal/run_example.sh
```

The script verifies the VCF record, corrected FASTA, and back-fill tables
against expected files. A successful run prints:

```text
Example run completed successfully.
```

## Output Files

For an output prefix such as `results/progenfixer`, ProGenFixer writes:

| File | Meaning | What to check |
| --- | --- | --- |
| `progenfixer.histo` | Read k-mer coverage histogram. | The main coverage peak should be consistent with read depth. Use this to choose `-c`, `-a`, and optional `--backfill-min-cov`. |
| `progenfixer.iterN.vcf` | Variant calls for iteration `N`. | Records should have expected contig names, 1-based positions, REF/ALT alleles, and `INFO` tags including `KMER_COV`, `VARTYPE`, and `SOURCE`. |
| `progenfixer.iterN.fasta` | Corrected reference after iteration `N`, written only when `--fix` is used and variants are found. | The final iteration FASTA is the corrected genome for downstream use. |
| `progenfixer.low_quality_zones` | Reference regions where k-mer support is low. | Long or numerous intervals can indicate low coverage, repeats, contamination, or parameter mismatch. |
| `progenfixer.iterN.novel.tsv` | Back-fill paths assembled from NGS-unique k-mers and anchored on both sides. | Accepted paths should have plausible anchors and coverage. These may also appear in VCF with `SOURCE=BACKFILL`. |
| `progenfixer.iterN.contamination.tsv` | NGS-unique k-mers that could not be anchored back to the reference. | Many entries can indicate contamination, mixed samples, or reads from sequences absent from the reference. |

## VCF Interpretation

The VCF `INFO` column contains:

| Field | Meaning |
| --- | --- |
| `KMER_COV` | K-mer coverage supporting the variant path. |
| `VARTYPE` | Variant class: `SUB`, `INS`, or `DEL`. |
| `SOURCE=VARCALL` | Reference-anchored variant calling by local path assembly. |
| `SOURCE=BACKFILL` | Recovery from NGS-unique k-mers with two-sided reference anchoring. |

For the bundled example, the expected variant is:

```text
ref	3	.	A	AGG	.	PASS	KMER_COV=5;VARTYPE=INS;SOURCE=BACKFILL
```

This means the corrected genome inserts `GG` after the anchored base at
position 3.

## Run-Level Success Criteria

A run is usually ready for downstream use when:

- The command exits with status 0.
- The read k-mer histogram has a clear coverage peak.
- Iteration-specific VCF files are produced.
- When `--fix` is used, the final corrected FASTA is produced.
- Later iterations report fewer or no new variants.
- `low_quality_zones` does not contain unexpected long intervals over regions
  that should be well covered.
- `contamination.tsv` is empty or contains only a small number of explainable
  entries for the dataset.

For very small examples, use smaller `-k`, `-c`, and `-a` values. For real
prokaryotic genomes, start with the defaults, inspect `*.histo`, and lower
coverage thresholds only when read depth justifies it.
