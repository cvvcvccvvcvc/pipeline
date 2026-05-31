nextflow.enable.dsl = 2

include { HW2_PIPELINE } from './modules/local/hw2'
include { SAMTOOLS_FAIDX } from './modules/nf-core/samtools/faidx'
include { BCFTOOLS_MPILEUP } from './modules/nf-core/bcftools/mpileup'

params.reads = ''
params.accession = ''
params.samplesheet = ''
params.reference = ''
params.outdir = 'results'
params.threads = 4
params.save_mpileup = false

def input_count = [params.reads, params.accession, params.samplesheet].count { it }
if( input_count != 1 ) {
    throw new IllegalArgumentException('Use exactly one input: --reads, --accession, or --samplesheet')
}

process FILTER_VARIANTS {
    tag "${group_meta.group}"
    publishDir "${params.outdir}/filtered_variants", mode: 'copy'

    input:
    tuple val(group_meta), path(vcfs)

    output:
    tuple val(group_meta), path("${group_meta.group}_filtered"), emit: filtered

    script:
    def vcf_args = vcfs.join(' ')
    """
    mkdir ${group_meta.group}_filtered
    for vcf in ${vcf_args}; do
        name=\$(basename "\$vcf" .vcf.gz)
        bcftools view -i 'QUAL>=20' -Oz -o ${group_meta.group}_filtered/\${name}.filtered.vcf.gz "\$vcf"
        tabix -p vcf -f ${group_meta.group}_filtered/\${name}.filtered.vcf.gz
    done
    """

    stub:
    """
    mkdir ${group_meta.group}_filtered
    touch ${group_meta.group}_filtered/${group_meta.group}.filtered.vcf.gz
    touch ${group_meta.group}_filtered/${group_meta.group}.filtered.vcf.gz.tbi
    """
}

workflow {
    HW2_PIPELINE()

    reference_for_index = HW2_PIPELINE.out.reference.map { meta, reference ->
        tuple(meta, reference, [])
    }
    SAMTOOLS_FAIDX(reference_for_index, false)

    reference_with_index = HW2_PIPELINE.out.reference
        .map { meta, reference -> tuple(meta, reference) }
        .join(SAMTOOLS_FAIDX.out.fai)
        .map { meta, reference, fai -> tuple(meta, reference, fai) }

    bam_for_variants = HW2_PIPELINE.out.bam.map { meta, bam, bai, flagstat ->
        tuple(meta, bam, [], [])
    }

    BCFTOOLS_MPILEUP(bam_for_variants, reference_with_index, params.save_mpileup)

    variants_by_group = BCFTOOLS_MPILEUP.out.vcf
        .map { meta, vcf -> tuple(meta.subMap(['group']), vcf) }
        .groupTuple()

    FILTER_VARIANTS(variants_by_group)
}
