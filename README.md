# ProGenFixer

ProGenFixer is a fast k-mer based tool for detecting and correcting variants
in prokaryotic genomes without read mapping. It compares a reference genome
against NGS reads, reports variants in VCF, and can iteratively write corrected
reference FASTA files.

## Features

- Mapping-free variant detection from FASTA/FASTQ reads, including gzipped
  inputs.
- Supports substitutions, insertions, and deletions.
- Iterative reference correction with `--fix`.
- Multi-threaded k-mer counting.
- Back-fill recovery of NGS-unique k-mers with VCF records tagged
  `SOURCE=BACKFILL`.
- Repeat-aware calling: variants carried by only some copies of a multi-copy
  repeat are placed on the right copy by read-level linkage (`SOURCE=REPEAT`),
  tandem-array expansions and contractions are genotyped from spanning reads
  (`SOURCE=TANDEM`), and copies that cannot be told apart are flagged
  `RepeatAmbiguous` instead of being dropped or guessed.
- Runnable example dataset with expected results.
- Apptainer definition and tag-triggered release workflow for binary archives.

## Quick Start

Build from source and run the bundled example:

```bash
git clone https://github.com/Scilence2022/ProGenFixer.git
cd ProGenFixer
make
bash examples/minimal/run_example.sh
```

The example checks itself against expected outputs. A successful run prints:

```text
Example run completed successfully.
```

The expected VCF record is:

```text
ref	3	.	A	AGG	.	PASS	KMER_COV=5;VARTYPE=INS;SOURCE=BACKFILL
```

See [examples/minimal/README.md](examples/minimal/README.md) for the full case
description and [docs/EXPECTED_RESULTS.md](docs/EXPECTED_RESULTS.md) for output
interpretation guidelines.

## Installation

### Build From Source

Prerequisites:

- C compiler such as GCC or Clang
- zlib development library
- `make`

Build:

```bash
make
```

Install to a user-controlled prefix:

```bash
make install PREFIX="$HOME/.local"
```

Then ensure `$HOME/.local/bin` is on `PATH`.

### Release Binaries

The repository includes a GitHub Actions release workflow that builds Linux and
macOS archives when a `v*` tag is pushed. After a release is published, users
can download `ProGenFixer-<tag>-<platform>.tar.gz` and the matching `.sha256`
file from GitHub Releases.

Release maintainers should follow [docs/RELEASE.md](docs/RELEASE.md).

### Apptainer

Build a container image from the repository root:

```bash
apptainer build progenfixer_v1.3.1.sif containers/Apptainer.def
```

Run:

```bash
apptainer run progenfixer_v1.3.1.sif --help
```

See [containers/README.md](containers/README.md) for a containerized example
run.

## Usage

```bash
./ProGenFixer [options] Reference NGS_files -o output_prefix
```

Arguments:

- `Reference`: reference genome in FASTA format.
- `NGS_files`: one or more FASTA/FASTQ read files, optionally gzipped.
- `-o output_prefix`: base path for output files.

Options:

| Option | Description | Default |
| --- | --- | --- |
| `-k INT` | K-mer size, 1–63. See [Long K-mers](#long-k-mers-k--32). | `31` |
| `-c INT` | Minimal reference k-mer coverage that opens a candidate variation region. | `3` |
| `-a INT` | Minimal k-mer coverage for variant calling and region-closing anchors. | auto: 35% of the k-mer depth estimated from the histogram, within 3–8 (8 when the depth cannot be estimated) |
| `-m INT` | Maximal k-mer coverage for assembly-based variant calling; `0` means no limit. | `0` |
| `-l INT` | Maximal assembly length. | `1000` |
| `-t INT` | Number of k-mer counting threads. | `3` |
| `-n INT` | Number of correction iterations. | `3` |
| `-o STR` | Base name for output files. | required |
| `--fix` | Apply detected variants and write corrected FASTA files. | off |
| `--no-backfill` | Disable back-fill of NGS-unique k-mers. | off |
| `--backfill-len INT` | Maximum extension length per side for back-fill. | uses `-l` |
| `--backfill-min-cov INT` | Minimum NGS k-mer coverage for back-fill. | uses `-a` |
| `--no-repeat-resolve` | Do not place variants in multi-copy repeats or genotype tandem arrays (skips the extra pass over the reads). | off |
| `--repeat-window INT` | Distance (bp) around a candidate repeat copy searched for copy-specific k-mers. | uses `-l` |
| `--bloom` | Drop k-mers seen only once in the reads with a Bloom filter before counting. Saves memory and costs one extra pass over the reads. See [Lower Memory With `--bloom`](#lower-memory-with---bloom). | off |
| `--bloom-bits INT` | Bloom filter size as 2^INT bits (21–40). Implies `--bloom`. | about 2 bits per input base |
| `-h`, `--help` | Show help. | |

## Run Examples

Variant detection only:

```bash
./ProGenFixer ref_genome.fa reads.fq -o results/progenfixer
```

Paired-end or multiple read files:

```bash
./ProGenFixer ref_genome.fa reads_1.fq.gz reads_2.fq.gz -o results/progenfixer
```

Iterative correction:

```bash
./ProGenFixer ref_genome.fa reads_1.fq.gz reads_2.fq.gz \
    -o results/progenfixer \
    -n 3 --fix
```

`-a` is chosen from the k-mer histogram unless given (the log line
`K-mer depth estimate: D; using -a N` shows the choice). It stays at 8 for
k-mer depths of about 23 and above, and is lowered for low-depth data, where a
fixed 8 rejects genuine single-copy paths. Thresholds can still be set by hand:

```bash
./ProGenFixer ref_genome.fa reads.fq.gz \
    -o results/progenfixer \
    -c 2 -a 5 --backfill-min-cov 5 --fix
```

### Long K-mers (k ≥ 32)

K-mers are packed 2 bits per base into an integer. ProGenFixer contains two
builds of the same code: 64-bit k-mers for k ≤ 31 and 128-bit k-mers for
32 ≤ k ≤ 63, chosen automatically from `-k`. Runs with k ≤ 31 behave exactly
as before.

```bash
./ProGenFixer ref_genome.fa reads_1.fq.gz reads_2.fq.gz -o results/progenfixer -k 51 --fix
```

A longer k spans more repeat copies with unique k-mers, but each read holds
fewer k-mers, so k-mer depth drops by (read length − k + 1) / read length.
With 150 bp reads at 40x, k = 63 leaves a k-mer depth of about 23. The
128-bit build also uses about twice the memory of the 64-bit build for the
same input; `--bloom` recovers much of it. On the simulated repeat benchmark
(300 kb, 40x, 150 bp paired-end reads) recovery was 69/78 at k = 31, 68/78 at
k = 41 and 65/78 at k = 63, with no false PASS records. With single-end reads
at k ≥ 51, one call per run was a path through a diverged paralog copy, so
prefer paired-end reads for long k. On simulated variants in the repeats of
the *E. coli* K-12 chromosome (40x and 20x, paired-end), k = 41–63 corrected a
few more variants close to copy-specific sequence; v1.3.0 produced 17 false
PASS records in 12 runs there (none at k = 31), which the repeat safeguards
added in v1.3.1 remove (0 false PASS records and no introduced errors). With
75 bp reads k = 63 leaves too few k-mers per read. k = 31 remains the
recommended default; use longer k only with long, deep reads and check the
calls.

### Lower Memory With `--bloom`

Most distinct k-mers in a read set are sequencing errors seen only once, and
they take up most of the NGS k-mer table. `--bloom` counts in two passes,
following [yak](https://github.com/lh3/yak) `count -b`:

1. The reads pass through a blocked Bloom filter, and a k-mer enters the table
   only from its second sighting.
2. The counts are reset and the reads are read again, counting only k-mers
   already in the table. Entries created by Bloom false positives end at count
   1 and are removed.

Every k-mer seen at least twice keeps its exact count, so with the default
thresholds (all of them at least 2) the VCF and FASTA outputs match a run
without `--bloom`. K-mers seen once have coverage 0, so `-c 1` or `-a 1` act
as 2. Bin 1 of `*.histo` is 0. The read files are read twice, so they must be
regular files, not pipes.

```bash
./ProGenFixer ref_genome.fa reads_1.fq.gz reads_2.fq.gz -o results/progenfixer --bloom --fix
```

The log reports the filter's fill and estimated false-positive rate. A high
rate only reduces the memory saved; it never changes counts. On a simulated
1 Mb genome at 60x with a 1% read error rate, `--bloom` cut the distinct
k-mers in the table from 13.2 M to 1.6 M and the peak memory of the counting
stage from 736 MB to 401 MB, with a 16 MiB filter. On two real bacterial read
sets of 0.33 and 0.39 Gb it lowered the peak memory of the whole run by 40–43%
(k = 31) with identical output; on a smaller read set (0.11 Gb of 75 bp reads)
the filter cost more than it saved, so `--bloom` pays off mainly for large
inputs.

## Output Files

For `-o results/progenfixer`, the main outputs are:

| File | Description |
| --- | --- |
| `results/progenfixer.histo` | Read k-mer coverage histogram. |
| `results/progenfixer.iterN.vcf` | VCF calls for iteration `N`. |
| `results/progenfixer.iterN.fasta` | Corrected reference after iteration `N`, written when `--fix` is enabled and variants are found. |
| `results/progenfixer.low_quality_zones` | Regions with low reference k-mer support. |
| `results/progenfixer.iterN.novel.tsv` | Back-fill paths anchored to the reference. |
| `results/progenfixer.iterN.contamination.tsv` | NGS-unique k-mers that could not be anchored. |
| `results/progenfixer.iterN.repeats.tsv` | Evidence and decision for every candidate repeat copy and every called tandem array (see [Repeat Regions](#repeat-regions)). |

The final corrected genome is the last generated `*.iterN.fasta`. If no
variants are found with `--fix`, the original reference remains unchanged.

## VCF Format

ProGenFixer writes VCFv4.5-compatible files with these metadata fields:

```text
##fileformat=VCFv4.5
##ProGenFixerVersion=v1.3.1
##INFO=<ID=KMER_COV,Number=1,Type=Integer,Description="K-mer coverage of the variant path">
##INFO=<ID=VARTYPE,Number=1,Type=String,Description="Variant type (INS, DEL, SUB)">
##INFO=<ID=SOURCE,Number=1,Type=String,Description="Origin of the variant call: VARCALL, BACKFILL, REPEAT or TANDEM">
##FILTER=<ID=RefSupported,Description="Alternative allele at a single-copy locus whose reference allele is also supported by the reads; not applied by --fix">
##FILTER=<ID=RepeatAmbiguous,Description="Allele present in the reads but its repeat copy could not be determined; not applied by --fix">
```

The `INFO` column includes:

- `KMER_COV`: k-mer coverage supporting the variant path.
- `VARTYPE`: `SUB`, `INS`, or `DEL`.
- `SOURCE`: `VARCALL` for reference-anchored assembly calls, `BACKFILL` for
  NGS-unique k-mer recovery, `REPEAT` for a back-fill allele placed on one of
  several repeat copies, or `TANDEM` for a tandem-array length change.
- For `SOURCE=REPEAT`: `REP_COPIES` (candidate copies), `ALT_COPIES`
  (copies estimated to carry the allele from the alt/ref k-mer coverage ratio),
  `LINK_ALT` / `LINK_REF` (reads or read pairs linking each allele to k-mers
  unique to this copy) and `RESOLVE` (`LINKED`, `ELIMINATION`, `ALL_COPIES`,
  or, for unapplied records, `AMBIGUOUS` / `MIXED` / `COPY_SWITCH`).
- For `SOURCE=TANDEM`: `PERIOD`, `SPAN_READS` and `SPAN_SUPPORT`.

Records with a FILTER other than `PASS` are reported but never applied by
`--fix`:

- `RepeatAmbiguous`: written for every candidate copy of an allele whose copy
  could not be determined.
- `RefSupported`: a back-fill allele at a single-copy locus where the reads
  also carry the reference allele (`REF_COV`). In a haploid genome this points
  to a sequence that is duplicated in the sample but not in the reference, or
  to a mixed sample. Applying such an allele would only swap one allele for the
  other, and the next iteration would swap it back.

## Repeat Regions

Two kinds of variation are invisible to reference-coverage detection:

- **A variant in only some copies of a multi-copy repeat** (rRNA operons, IS
  elements, paralogs). The reference k-mers keep the coverage contributed by
  the unchanged copies, so no low-coverage region opens. Back-fill assembles
  the alternative allele, but its anchor k-mers occur in every copy.
- **A tandem-array expansion or contraction** when the array is at least one
  unit longer than `k`. Adding or removing a unit creates no new k-mer.

ProGenFixer resolves both from one additional pass over the reads:

1. Every placement of a multi-copy back-fill allele becomes a candidate copy.
   Reference k-mers within `--repeat-window` bp that are unique to that copy
   act as markers. A read, or a read pair when two files with matching read
   names are given, that contains an alt-allele k-mer and a marker links the
   allele to that copy; reads with the reference allele and a marker link the
   reference allele to it.
2. Copies with consistent links (at least 2, 80% agreement) are decided
   directly. If the remaining copies are all linked to the reference allele
   and the coverage ratio says exactly that many copies carry the allele, the
   unlinked copies are inferred by elimination. A copy linked to both alleles
   (`MIXED`, usually an extra copy in the sample) is never inferred. Everything
   else is written as `RepeatAmbiguous`.
3. Each tandem array is bracketed by the nearest reference-unique k-mers.
   Reads containing one flank k-mer and at least 12 bases of the other flank
   report the sample's array; the most common length and its per-base
   consensus are compared with the reference.

The local path assembler is also repeat-aware: when several paths join a
region's anchors it prefers paths whose differing k-mers are new rather than
borrowed from another copy of the genome. A path that only reproduces another
copy's sequence is rejected when the reference allele it replaces is still in
the reads. For paralog pairs whose coverage matches one copy instead of two, the
call is held back until back-fill has run and is dropped if back-fill places a
competing allele within k bp (the path was a detour through the paralog).
When the reference k-mers a path replaces occur at several loci, the region
is shared by repeat copies and the walk cannot tell whose allele it
assembled: the call is dropped if another path of the region carries a second
new allele or if the allele is two edits at least k-1 bp apart (which a walk
can join across two copies), and otherwise held back in the same way unless a
replaced single-copy k-mer or the allele's coverage (all copies carry it)
settles it. Insertions of at least k bp that copy sequence from elsewhere in
the genome are held back too. A deletion path without a k-mer of its own (a
jump between two repeat copies) is rejected when the deleted sequence is
still in the reads. A repeat-resolution allele made of two such edits is
never applied (`COPY_SWITCH`). These situations hardly arise at the default
k = 31 but are common at k = 41-63.

Short reads cannot place a variant that lies farther from every copy-specific
base than the read (or fragment) length. Such variants are reported as
`RepeatAmbiguous` at each candidate copy, with the evidence in
`*.repeats.tsv`. Paired-end input increases the reach from the read length
to the fragment length.

## Testing

Run all regression tests:

```bash
make test
```

The test suite covers variation application, back-fill VCF emission, low
coverage region detection, the bundled example dataset, repeat-region
recovery on a simulated genome (see
[tests/repeat_benchmark](tests/repeat_benchmark)), `--bloom` giving the
same outputs as the exact count, and k-mers longer than 31.

## How It Works

1. Builds a k-mer database from the NGS reads.
2. Counts reference k-mers and identifies low-support candidate regions.
3. Assembles local variant paths and writes VCF records.
4. Optionally back-fills NGS-unique k-mers that can be anchored on both sides.
5. Places back-fill alleles that fall in multi-copy repeats and genotypes
   tandem arrays from a read-level pass (see [Repeat Regions](#repeat-regions)).
6. Optionally applies variants to produce corrected FASTA files for iterative
   refinement.

This approach is designed for haploid prokaryotic genomes with relatively
simple variation patterns.

## Limitations

- Designed primarily for haploid prokaryotic genomes.
- `-k` is at most 63 (128-bit k-mers). k ≥ 32 uses about twice the memory
  of k ≤ 31.
- Complex structural variants may require additional validation.
- A variant deep inside a long identical repeat (farther from any
  copy-specific base than the fragment length) cannot be assigned to a copy
  with short reads; it is reported as `RepeatAmbiguous`.
- Parameter choices should be guided by read depth and the `*.histo` file.
- High contamination or mixed samples can increase unanchored entries in
  `*.contamination.tsv`.

## Web Platform

A companion web-based platform offering a ready-to-use interface is available at <https://progenfixer.biodesign.ac.cn>.

## Citation

If you use ProGenFixer in your research, please cite:

Song, L., Wang, M., Liao, X., Wu, J., Shi, Z., Wang, R., Li, H., Liu, L., He, B., Ni, X., Li, Q., Li, J., Ma, H., Zheng, P., Sun, J., & Ma, Y. (2026). ProGenFixer: An Ultrafast and Accurate Tool for Correcting Prokaryotic Genome Sequences Using a Mapping-Free Algorithm. *Computational and Structural Biotechnology Journal*, 35(1). https://doi.org/10.34133/csbj.0183

## License

ProGenFixer is licensed under the GNU General Public License v3.0 or later.
See [LICENSE](LICENSE). `bbf.h` is adapted from [yak](https://github.com/lh3/yak)
(MIT License).

## Contact

For questions or support, please contact Lifu Song at songlf@tib.cas.cn.
