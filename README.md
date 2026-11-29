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
apptainer build progenfixer_v1.1.0.sif containers/Apptainer.def
```

Run:

```bash
apptainer run progenfixer_v1.1.0.sif --help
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
| `-k INT` | K-mer size. | `31` |
| `-c INT` | Minimal reference k-mer coverage that opens a candidate variation region. | `3` |
| `-a INT` | Minimal k-mer coverage for variant calling and region-closing anchors. | `8` |
| `-m INT` | Maximal k-mer coverage for assembly-based variant calling; `0` means no limit. | `0` |
| `-l INT` | Maximal assembly length. | `1000` |
| `-t INT` | Number of k-mer counting threads. | `3` |
| `-n INT` | Number of correction iterations. | `3` |
| `-o STR` | Base name for output files. | required |
| `--fix` | Apply detected variants and write corrected FASTA files. | off |
| `--no-backfill` | Disable back-fill of NGS-unique k-mers. | off |
| `--backfill-len INT` | Maximum extension length per side for back-fill. | uses `-l` |
| `--backfill-min-cov INT` | Minimum NGS k-mer coverage for back-fill. | uses `-a` |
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

Lower thresholds for low-depth data after inspecting the histogram:

```bash
./ProGenFixer ref_genome.fa reads.fq.gz \
    -o results/progenfixer \
    -c 2 -a 5 --backfill-min-cov 5 --fix
```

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

The final corrected genome is the last generated `*.iterN.fasta`. If no
variants are found with `--fix`, the original reference remains unchanged.

## VCF Format

ProGenFixer writes VCFv4.5-compatible files with these metadata fields:

```text
##fileformat=VCFv4.5
##ProGenFixerVersion=v1.1.0
##INFO=<ID=KMER_COV,Number=1,Type=Integer,Description="K-mer coverage of the variant path">
##INFO=<ID=VARTYPE,Number=1,Type=String,Description="Variant type (INS, DEL, SUB)">
##INFO=<ID=SOURCE,Number=1,Type=String,Description="Origin of the variant call: VARCALL or BACKFILL">
```

The `INFO` column includes:

- `KMER_COV`: k-mer coverage supporting the variant path.
- `VARTYPE`: `SUB`, `INS`, or `DEL`.
- `SOURCE`: `VARCALL` for reference-anchored assembly calls or `BACKFILL` for
  NGS-unique k-mer recovery.

## Testing

Run all regression tests:

```bash
make test
```

The test suite covers variation application, back-fill VCF emission, low
coverage region detection, and the bundled example dataset.

## How It Works

1. Builds a k-mer database from the NGS reads.
2. Counts reference k-mers and identifies low-support candidate regions.
3. Assembles local variant paths and writes VCF records.
4. Optionally back-fills NGS-unique k-mers that can be anchored on both sides.
5. Optionally applies variants to produce corrected FASTA files for iterative
   refinement.

This approach is designed for haploid prokaryotic genomes with relatively
simple variation patterns.

## Limitations

- Designed primarily for haploid prokaryotic genomes.
- Complex structural variants may require additional validation.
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
See [LICENSE](LICENSE).

## Contact

For questions or support, please contact Lifu Song at songlf@tib.cas.cn.
