# Container Usage

ProGenFixer includes a minimal Apptainer definition for environments where
users cannot or do not want to compile directly on the host.

Build the image from the repository root:

```bash
apptainer build progenfixer_v1.3.1.sif containers/Apptainer.def
```

Run help:

```bash
apptainer run progenfixer_v1.3.1.sif --help
```

Run the bundled example through the container:

```bash
mkdir -p examples/minimal/container_output
apptainer run \
    --bind "$PWD:/work" \
    progenfixer_v1.3.1.sif \
    -k 3 -c 3 -a 5 -n 1 --fix \
    -o /work/examples/minimal/container_output/progenfixer_example \
    /work/examples/minimal/ref.fa \
    /work/examples/minimal/reads.fa
```

The expected VCF record is:

```text
ref	3	.	A	AGG	.	PASS	KMER_COV=5;VARTYPE=INS;SOURCE=BACKFILL
```
