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
| `progenfixer.iterN.contamination.tsv` | NGS-unique k-mers that could not be anchored back to the reference. `REASON` is `RIGHT_FAIL` / `LEFT_FAIL` for k-mers whose own walk failed, `SHARED_FAIL` for k-mers on an earlier failed walk. | Many entries can indicate contamination, mixed samples, or reads from sequences absent from the reference. |
| `progenfixer.iterN.repeats.tsv` | One row per candidate repeat copy of a multi-copy allele (`REPEAT`) and per called tandem array (`TANDEM`), with the linkage or spanning-read evidence and the decision. | `LINKED` copies should show clearly more `link_alt` than `link_ref`; `AMBIGUOUS` copies had no copy-specific reads and `COPY_SWITCH` alleles may join the edits of two copies; neither is applied by `--fix`. |

## VCF Interpretation

The VCF `INFO` column contains:

| Field | Meaning |
| --- | --- |
| `KMER_COV` | K-mer coverage supporting the variant path. |
| `VARTYPE` | Variant class: `SUB`, `INS`, or `DEL`. |
| `SOURCE=VARCALL` | Reference-anchored variant calling by local path assembly. |
| `SOURCE=BACKFILL` | Recovery from NGS-unique k-mers with two-sided reference anchoring. |
| `SOURCE=REPEAT` | Back-fill allele with several candidate repeat copies, placed by reads linking it to copy-specific k-mers. See `REP_COPIES`, `ALT_COPIES`, `LINK_ALT`, `LINK_REF`, `RESOLVE`. |
| `SOURCE=TANDEM` | Tandem-array length change genotyped from reads spanning the array. See `PERIOD`, `SPAN_READS`, `SPAN_SUPPORT`. |

Records with a FILTER other than `PASS` are never applied by `--fix`:

- `FILTER=RepeatAmbiguous` marks an allele that is present in the reads but
  whose repeat copy could not be determined; one record is written per
  candidate copy.
- `FILTER=RefSupported` marks a back-fill allele at a single-copy locus whose
  reference allele is also carried by the reads (`REF_COV`): a sequence
  duplicated in the sample but not in the reference, or a mixed sample.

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
