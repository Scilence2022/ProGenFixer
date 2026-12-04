# Changelog

## v2.0 - 2026-12-04

- Major version release aligning with manuscript publication. All features and
  improvements from v1.3.1 are included. No functional changes from v1.3.1.

## v1.3.1 - 2026-11-30

- Repeat safeguards for long k-mers. On variants simulated in the repeats of
  the E. coli K-12 chromosome, k = 41–63 gave 17 false PASS records and 14
  introduced errors in 12 runs (none at k = 31). They came from four
  situations that need k > 31 to become common: reference k-mers near repeat
  boundaries become single-copy and k-mer depth falls, so coverage-drop
  regions open next to repeats while their anchors and paths still run
  through repeat copies. Each is now caught after the path is chosen, so
  path selection itself is unchanged:
  - the reference k-mers a VARCALL path replaces occur at several loci, so
    the same region and paths exist at every copy (e.g. paralogous variants
    less than k bp apart): the call is dropped if another path of the region
    carries a second new allele or the allele is two edits at least k-1 bp
    apart (see below), and otherwise held back like a suspect detour path
    unless a replaced single-copy k-mer or the allele's coverage (all copies
    carry it) places it;
  - a deletion path with no k-mer of its own (a jump between two repeat
    copies across a coverage dip) is rejected when the deleted single-copy
    sequence is still in the reads, the same test fully borrowed paths get;
  - an insertion of at least k bp that partly copies sequence from elsewhere
    in the genome (an extra tandem unit walked from a multi-copy anchor) is
    held back;
  - a repeat-resolution allele made of two edits at least k-1 bp apart, which
    a walk can join across two copies that share k-1 bases, is flagged
    (`RepeatAmbiguous`, `RESOLVE=COPY_SWITCH`) instead of passed.

  E. coli repeat benchmark (40x and 20x, seeds 11/12): false PASS records at
  k = 41/51/63 went from 4/7/6 to 0/0/0, introduced errors from 2/5/7 to
  0/0/0, and recovered variants from 527/513/525 to 529/515/526. Simulated
  200 kb genomes (21 datasets, 15–60x): at k = 63 false PASS records 2 -> 0,
  introduced errors 2 -> 0, recovered 1347 -> 1346 (a variant carried by two
  of three repeat copies is now flagged at one copy); k = 41 and 51 are
  unchanged. Output at k = 31 is byte-identical on all 25 datasets apart from
  the `RESOLVE` header description. `tests/test_large_k.sh` gains a
  paralog-pair case (variants of two repeat copies 31 bp apart) that v1.3.0
  failed at k = 41 and 51.

## v1.3.0 - 2026-11-30

- Added `--bloom` (and `--bloom-bits INT`): an optional Bloom filter pre-pass
  that keeps k-mers seen only once in the reads out of the NGS k-mer table.
  Counting takes two passes over the reads (as in yak `count -b`), so every
  k-mer seen at least twice keeps its exact count and outputs are unchanged
  at the default thresholds. On a simulated 1 Mb genome at 60x with 1% read
  errors the table shrank from 13.2 M to 1.6 M k-mers and the counting stage
  from 736 MB to 401 MB peak memory. The filter (`bbf.h`) is adapted from
  [yak](https://github.com/lh3/yak)'s cache-line blocked Bloom filter, with
  one filter per hash-table partition so counting threads need no locks.
- `-k` now accepts up to 63 (previously 31; larger values were not rejected
  and silently produced wrong counts). ProGenFixer.c is compiled twice, with
  64-bit k-mers (k <= 31) and 128-bit k-mers (32 <= k <= 63), and `main`
  hands k > 31 to the 128-bit copy, so runs with k <= 31 give byte-identical
  output and keep their speed and memory. The 128-bit table uses its own
  invertible hash: `hash64()`'s shift pattern would leave the partition and
  bucket bits blind to the first ~30 bases of a long k-mer. On the
  simulated repeat benchmark (40x, paired-end) k = 41 and 63 recover 68/78
  and 65/78 variants with no false PASS records (69/78 at k = 31). On variants
  simulated in the repeats of the E. coli K-12 chromosome, k = 41–63 produced
  17 false PASS records in 12 runs (none at k = 31); k = 31 stays the default.
- On three real bacterial datasets, `--bloom` gave output identical to runs
  without it; it lowered peak memory by 40–43% for the two larger read sets
  (0.33 and 0.39 Gb) and raised it by 7% for a 0.11 Gb read set.

## v1.2.1 - 2026-11-29

- Back-fill sibling anchors: a placement through a sibling anchor is now
  kept when it describes the same allele on either strand. Previously an
  allele found on a forward-strand repeat copy was compared with its
  placement on a reverse-strand copy by plain string equality, so the
  correct copy could be dropped and the allele emitted at the wrong copy
  (found in the simulated repeat benchmark; 1 of 21 datasets).

## v1.2.0 - 2026-11-29

- `-a` is now chosen from the k-mer histogram when not given: 35% of the
  single-copy k-mer depth, within 3-8 (8, the former default, at k-mer depth
  >= ~23, so normal-coverage runs are unchanged). On E. coli real reads
  subsampled to ~15x (k-mer depth 7) this raises restored spikes from 141 to
  290 of 300 and cuts substitution differences to the full-coverage result
  from 189 to 19. On the simulated benchmark at 15-20x it removes most
  outright misses (single-copy regions 8/14 -> 0/1 missed).
- Tandem arrays are anchored on up to 8 unique k-mers per flank instead of
  one, so reads with a sequencing error next to the array still count.

- Fixed `hash64i()`, which did not invert `hash64()` for k >= 15. Back-fill
  reconstructs NGS k-mers from their hashes, so with the default k=31 it
  reconstructed invalid k-mers, flagged every NGS-unique k-mer as
  contamination and never recovered a variant. Only very small k (as in the
  bundled example) worked.
- Added repeat resolution (on by default; `--no-repeat-resolve` disables it):
  - back-fill alleles whose anchors occur in several repeat copies are placed
    by read-level linkage to copy-specific k-mers, using read pairs when two
    files with matching read names are given (`SOURCE=REPEAT`);
  - copies that cannot be determined are reported with
    `FILTER=RepeatAmbiguous` and are not applied by `--fix`;
  - tandem arrays longer than k are genotyped from reads spanning them
    (`SOURCE=TANDEM`);
  - new per-iteration report `<prefix>.iterN.repeats.tsv` and option
    `--repeat-window`.
- Back-fill now treats sibling anchors (repeat copies that diverge exactly at
  the anchor's outer base) as alternative placements instead of picking one
  arbitrarily.
- Local path assembly prefers paths with new k-mers over paths borrowed from
  another repeat copy, and rejects a borrowed path when the reference allele
  it replaces is still present in the reads. For paralog pairs whose coverage
  matches one copy instead of two, the call is held back and dropped if
  back-fill places a competing allele within k bp. This removes false calls in
  diverged paralogs.
- Back-fill no longer applies an allele at a single-copy locus when the reads
  also carry the reference allele; such records get `FILTER=RefSupported`.
  Now that back-fill runs, this prevents `--fix` from swapping such alleles
  back and forth between iterations (seen on real E. coli reads). The bundled
  example now uses reads that all carry the insertion; a 50/50 mixture of the
  old example is covered by `tests/test_backfill_vcf_emit.sh` and yields
  `RefSupported`.
- Back-fill walks are much faster: O(1) visited-set, one orientation per
  start k-mer (the reverse one mirrored the same search), the left walk is
  skipped once the right walk has failed, and k-mers proven unanchorable by a
  failed walk are not walked again (`SHARED_FAIL` in contamination.tsv).
  Back-fill deletions are limited to `--backfill-len` + k bases.
- Added a simulated repeat-region benchmark (`tests/repeat_benchmark`) and
  `tests/test_repeat_resolution.sh`.
- On the E. coli MG1655 real-read spike-in benchmark (300 substitutions) the
  results are unchanged versus v1.1.0 (298/300 restored, same number of other
  differences) and the run is ~15% faster.

## v1.1.0 - 2026-07-08

- Added a runnable minimal example dataset with expected VCF, corrected FASTA,
  novel-path, and contamination outputs.
- Added guidance for interpreting ProGenFixer outputs and checking whether a
  run completed as expected.
- Added `make test`, `make install`, and `make uninstall` targets.
- Added an Apptainer definition for containerized execution.
- Added a tag-triggered GitHub Actions workflow for release binary archives.
- Centralized the program version string used by `--help` and VCF headers.
