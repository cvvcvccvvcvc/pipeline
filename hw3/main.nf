nextflow.enable.dsl = 2

include { HW2_PIPELINE } from './modules/local/hw2'
include { SAMTOOLS_FAIDX } from './modules/nf-core/samtools/faidx'
include { BCFTOOLS_MPILEUP } from './modules/nf-core/bcftools/mpileup'

params.reads = ''
params.accession = ''
params.reference = ''
params.outdir = 'results'
params.threads = 4
params.save_mpileup = false

if( params.reads && params.accession ) {
    throw new IllegalArgumentException('Use either --reads or --accession, not both')
}
if( !params.reads && !params.accession ) {
    throw new IllegalArgumentException("Provide --reads 'data/sample_{1,2}.fq.gz' or --accession")
}

workflow {
    HW2_PIPELINE()

    reference_for_index = HW2_PIPELINE.out.reference.map { sample, reference ->
        tuple([id: sample], reference, [])
    }
    SAMTOOLS_FAIDX(reference_for_index, false)

    reference_with_index = HW2_PIPELINE.out.reference
        .map { sample, reference -> tuple([id: sample], reference) }
        .join(SAMTOOLS_FAIDX.out.fai)
        .map { meta, reference, fai -> tuple(meta, reference, fai) }

    bam_for_variants = HW2_PIPELINE.out.bam.map { sample, bam, bai, flagstat ->
        tuple([id: sample], bam, [], [])
    }

    BCFTOOLS_MPILEUP(bam_for_variants, reference_with_index, params.save_mpileup)
}
