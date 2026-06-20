# Bioinformatics Nextflow Pipelines

Coursework repository with a progression of small Nextflow DSL2 pipelines for
paired-end short-read analysis. The workflows cover read quality control,
adapter trimming, optional de novo assembly or reference-based mapping, coverage
summary plots, and variant calling/filtering.

## Repository layout

| Path | Description |
| --- | --- |
| `report_hw1.pdf` | Initial homework report. |
| `hw2/` | Single-sample paired-end pipeline with FastQC, Trimmomatic, SPAdes, BWA, samtools, and coverage plotting. |
| `hw3/` | Modularized HW2 pipeline with nf-core `samtools/faidx` and `bcftools/mpileup` modules for variant calling. |
| `hw4/` | Multi-sample extension with samplesheet input, sample groups, and final VCF filtering. |

Each pipeline directory contains its own `README.md` with run examples and
pipeline-specific details.

## Main features

- Local paired FASTQ input or SRA accession input.
- Optional external reference FASTA; otherwise contigs are assembled with
  SPAdes and used as the reference.
- Raw and trimmed FastQC reports.
- Sorted BAM, BAM index, flagstat, coverage table, coverage summary, and
  coverage PNG.
- HW3/HW4 variant calling with `bcftools mpileup`.
- HW4 grouped multi-sample processing from a CSV samplesheet.
- Docker and conda execution profiles for reproducible runs.

## Quick start

Requirements:

- Java 17+
- Nextflow 24.10+
- Docker, or conda for the local/cluster profiles in `hw3/` and `hw4/`

Run one of the pipelines from its directory. For multi-sample input, prepare a
CSV samplesheet as described in `hw4/README.md`:

```bash
cd hw4
nextflow run . -profile container \
  --samplesheet samplesheet.csv \
  --outdir results
```

For single-sample paired reads:

```bash
cd hw3
nextflow run main.nf -profile container \
  --reads '/path/to/sample_{1,2}.fastq.gz' \
  --outdir results_sample
```

## Outputs

Pipeline results are written under the selected `--outdir`, usually with these
subdirectories:

- `qc/` - raw and trimmed FastQC reports
- `reads/trimmed/` - trimmed read pairs
- `assembly/` - SPAdes contigs when no external reference is provided
- `mapping/` - sorted BAM, BAI, and flagstat files
- `coverage/` - depth table, summary table, and PNG coverage plot
- `reference/` - FASTA index files in HW3/HW4
- `variants/` - VCF files from HW3/HW4
- `filtered_variants/` - filtered grouped VCF files from HW4

Generated Nextflow work directories, logs, FASTQ files, and result folders are
ignored by Git.
