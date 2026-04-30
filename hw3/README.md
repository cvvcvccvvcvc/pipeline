# HW3 Nextflow pipeline

This is the HW2 paired-end FASTQ pipeline moved to modules, with nf-core
`SAMTOOLS_FAIDX` and `BCFTOOLS_MPILEUP` added for variant calling.

The pipeline accepts either local paired FASTQ files or an SRA accession.
If `--reference` is not provided, SPAdes contigs are used as the reference.

## Profiles

- `local`: runs on the current machine and uses a local conda environment path passed with `--conda_env`.
- `cluster`: runs on the current machine and creates a conda environment from `envs/hw3.yml`.
- `container`: runs all processes in the Docker image from `--container`.

## Docker image

```bash
docker login
docker build --platform linux/amd64 -t cvvcvccvvcvc/hw3-nextflow:latest .
docker push cvvcvccvvcvc/hw3-nextflow:latest
```

If your Docker Hub username is different:

```bash
docker tag cvvcvccvvcvc/hw3-nextflow:latest YOUR_DOCKERHUB_USER/hw3-nextflow:latest
docker push YOUR_DOCKERHUB_USER/hw3-nextflow:latest
```

Then pass it with `--container YOUR_DOCKERHUB_USER/hw3-nextflow:latest`.

## Run examples

```bash
nextflow run main.nf -profile container \
  --reads '../hw2/data/ERR3163178_{1,2}.fastq.gz' \
  --outdir results_ERR3163178
```

```bash
nextflow run main.nf -profile local \
  --conda_env /path/to/hw3/env \
  --reads '../hw2/data/ERR3163178_{1,2}.fastq.gz' \
  --outdir results_ERR3163178
```

```bash
nextflow run main.nf -profile cluster \
  --reads '../hw2/data/ERR3163178_{1,2}.fastq.gz' \
  --outdir results_ERR3163178
```

The local and cluster profiles require `conda` on `PATH`.

Main outputs are written under `qc/`, `reads/trimmed/`, `assembly/`, `mapping/`,
`coverage/`, `reference/`, and `variants/` inside `--outdir`.
