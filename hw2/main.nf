nextflow.enable.dsl = 2

params.reads = ''
params.accession = ''
params.reference = ''
params.outdir = 'results'
params.threads = 4

if( params.reads && params.accession ) {
    throw new IllegalArgumentException('Use either --reads or --accession, not both')
}
if( !params.reads && !params.accession ) {
    throw new IllegalArgumentException("Provide paired-end reads with --reads 'data/sample_{1,2}.fq.gz' or an SRA run with --accession")
}

process download_sra {
    publishDir "${params.outdir}/reads/raw", mode: 'copy'

    input:
        val accession

    output:
        tuple val(accession), path("${accession}_*.fastq.gz")

    script:
    """
    fasterq-dump --threads ${params.threads} --outdir . ${accession}

    if [[ ! -s ${accession}_1.fastq || ! -s ${accession}_2.fastq ]]; then
        echo "ERROR: accession ${accession} did not produce paired FASTQ files (${accession}_1.fastq and ${accession}_2.fastq)." >&2
        echo "This pipeline supports paired-end reads only." >&2
        ls -lh >&2
        exit 1
    fi

    if [[ -s ${accession}.fastq ]]; then
        echo "ERROR: accession ${accession} also produced unpaired reads (${accession}.fastq)." >&2
        echo "This pipeline refuses mixed/single-end layouts." >&2
        exit 1
    fi

    gzip -f ${accession}_1.fastq ${accession}_2.fastq
    """
}

process run_qc {
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
        tuple val(reads_type), val(reads_label), path(reads)

    output:
        path "${reads_type}_${reads_label}_fastqc"

    script:
    def read_args = reads.join(' ')
    """
    mkdir ${reads_type}_${reads_label}_fastqc
    fastqc --threads ${params.threads} -o ${reads_type}_${reads_label}_fastqc ${read_args}
    """
}

process trimm {
    publishDir "${params.outdir}/reads/trimmed", mode: 'copy'

    input:
        tuple val(reads_label), path(reads)

    output:
        tuple val(reads_label), path("${reads_label}_R*_trimmed.fq.gz")

    script:
    """
    ADAPTERS=\$(find \${CONDA_PREFIX:-/opt/conda} /usr/local -name TruSeq3-PE.fa -print -quit 2>/dev/null)
    test -n "\$ADAPTERS"

    trimmomatic PE -threads ${params.threads} ${reads[0]} ${reads[1]} \
        ${reads_label}_R1_trimmed.fq.gz ${reads_label}_R1_unpaired.fq.gz \
        ${reads_label}_R2_trimmed.fq.gz ${reads_label}_R2_unpaired.fq.gz \
        ILLUMINACLIP:\$ADAPTERS:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36
    """
}

process assemble {
    publishDir "${params.outdir}/assembly", mode: 'copy'

    input:
        tuple val(reads_label), path(reads)

    output:
        tuple val(reads_label), path("${reads_label}_contigs.fasta")

    script:
    """
    spades.py --only-assembler -t ${params.threads} \
        -1 ${reads[0]} \
        -2 ${reads[1]} \
        -o spades_out

    cp spades_out/contigs.fasta ${reads_label}_contigs.fasta
    """
}

process bwa_align {
    input:
        tuple val(reads_label), path(reads), path(reference)

    output:
        tuple val(reads_label), path("${reads_label}.sam")

    script:
    """
    cp ${reference} reference.fa
    bwa index reference.fa
    bwa mem -t ${params.threads} reference.fa ${reads[0]} ${reads[1]} > ${reads_label}.sam
    """
}

process sort_bam {
    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
        tuple val(reads_label), path(sam)

    output:
        tuple val(reads_label), path("${reads_label}.sorted.bam"), path("${reads_label}.sorted.bam.bai"), path("${reads_label}.flagstat.txt")

    script:
    """
    samtools sort -@ ${params.threads} -o ${reads_label}.sorted.bam ${sam}
    samtools index ${reads_label}.sorted.bam
    samtools flagstat ${reads_label}.sorted.bam > ${reads_label}.flagstat.txt
    """
}

process plot_coverage {
    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
        tuple val(reads_label), path(bam), path(bai), path(flagstat)

    output:
        path "${reads_label}.coverage.tsv"
        path "${reads_label}.coverage_summary.tsv"
        path "${reads_label}.coverage.png"

    script:
    """
    samtools depth -aa ${bam} > ${reads_label}.coverage.tsv
    plot_coverage.py ${reads_label}.coverage.tsv ${reads_label}.coverage.png ${reads_label}.coverage_summary.tsv ${reads_label}
    """
}

workflow {
    main:
        if( params.accession ) {
            input_reads = download_sra(channel.of(params.accession))
        } else {
            input_reads = channel.fromFilePairs(params.reads, checkIfExists: true)
        }

        raw_qc_input = input_reads.map { reads_label, reads -> tuple('raw', reads_label, reads) }

        trimmed_reads = trimm(input_reads)

        trimmed_qc_input = trimmed_reads.map { reads_label, reads -> tuple('trimmed', reads_label, reads) }
        run_qc(raw_qc_input.mix(trimmed_qc_input))

        if( params.reference ) {
            reference = file(params.reference, checkIfExists: true)
            mapping_input = trimmed_reads.map { reads_label, reads -> tuple(reads_label, reads, reference) }
        } else {
            assembled_reference = assemble(trimmed_reads)
            mapping_input = trimmed_reads.join(assembled_reference)
        }

        aligned_reads = bwa_align(mapping_input)
        sorted_bam = sort_bam(aligned_reads)
        plot_coverage(sorted_bam)
}
