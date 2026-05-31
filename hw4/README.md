# HW4 Nextflow pipeline

This pipeline extends HW3 with multi-sample input from a CSV file, grouping by
sample metadata, and a final variant filtering process.

The pipeline accepts exactly one input mode:

- `--samplesheet`: CSV with multiple paired-end samples
- `--reads`: one local paired-end FASTQ pattern
- `--accession`: one SRA accession

If `--reference` is not provided, SPAdes contigs are used as the reference.

## Samplesheet

The CSV file must contain these columns:

```csv
sample,group,fastq_1,fastq_2
sample_a,virus_a,/path/to/sample_a_R1.fastq.gz,/path/to/sample_a_R2.fastq.gz
sample_b,virus_a,/path/to/sample_b_R1.fastq.gz,/path/to/sample_b_R2.fastq.gz
```

Samples are processed separately, variant VCF files are grouped by `group`, and
the grouped VCF files are passed to `FILTER_VARIANTS`.

## Profiles

- `local`: uses a local conda environment path passed with `--conda_env`
- `cluster`: creates a conda environment from `envs/hw3.yml`
- `container`: runs with Docker image from `--container`

## Run examples

```bash
nextflow run . -profile container \
  --samplesheet samplesheet.csv \
  --outdir results
```

```bash
nextflow run . -profile local \
  --conda_env /path/to/hw3/env \
  --samplesheet samplesheet.csv \
  --outdir results
```

```bash
nextflow run . -profile cluster \
  --samplesheet samplesheet.csv \
  --outdir results
```

To test the final filtering process with its stub:

```bash
nextflow run . -profile container \
  --samplesheet samplesheet.csv \
  --outdir results_stub \
  -stub-run
```

Main outputs are written under `qc/`, `reads/trimmed/`, `assembly/`,
`mapping/`, `coverage/`, `reference/`, `variants/`, and `filtered_variants/`
inside `--outdir`.

## Docker image

The container profile reuses the HW3 dependency image because HW4 does not add
new command-line tools.

```bash
docker build --platform linux/amd64 -t cvvcvccvvcvc/hw3-nextflow:latest .
docker push cvvcvccvvcvc/hw3-nextflow:latest
```
