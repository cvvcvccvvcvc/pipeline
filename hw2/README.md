# HW2 Nextflow pipeline

Pipeline for paired-end FASTQ reads.

It does:

1. FastQC for raw reads.
2. Trimmomatic.
3. FastQC for trimmed reads.
4. SPAdes assembly, unless `--reference` is given.
5. BWA mapping.
6. Coverage table and plot.

Only paired-end reads are supported.

## Requirements

- Java 17+
- Nextflow
- Docker Desktop

Build the Docker image once:

```bash
docker build --platform linux/amd64 -t hw2-nextflow:latest .
```

On my Mac I also had to add Docker credential helpers to `PATH`:

```bash
export PATH="/Applications/Docker.app/Contents/Resources/bin:$PATH"
```

## Run

With local reads:

```bash
nextflow run main.nf \
  --reads 'data/ERR3163178_{1,2}.fastq.gz' \
  --outdir results_ERR3163178 \
  -resume
```

With an SRA accession:

```bash
nextflow run main.nf \
  --accession DRR030302 \
  --outdir results_DRR030302 \
  -resume
```

The SRA mode expects paired-end data. If `fasterq-dump` does not produce `_1.fastq` and `_2.fastq`, the pipeline stops.

## Reference

Without `--reference`, reads are assembled with SPAdes and then mapped back to the assembled contigs.

With `--reference`, SPAdes is skipped and reads are mapped to the given FASTA:

```bash
nextflow run main.nf \
  --reads 'data/ERR3163178_{1,2}.fastq.gz' \
  --reference reference.fa \
  --outdir results_ERR3163178_ref \
  -resume
```

## Output

Main output folders:

- `qc/` - raw and trimmed FastQC reports
- `reads/trimmed/` - trimmed read pairs
- `assembly/` - SPAdes contigs, if no reference was given
- `mapping/` - sorted BAM, BAI, and flagstat
- `coverage/` - depth table, summary table, and PNG plot
