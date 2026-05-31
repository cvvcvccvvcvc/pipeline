params.input_reads_folder = ''

process run_qc {
    input:
        val reads_type
        tuple val(reads_label), path(reads)
    output:
        path "${reads_type}_qc_report/", type:'folder'
    script:
    """
    mkdir ${reads_type}_qc_report
    fastqc -o ${reads_type}_qc_report/ $reads
    """
}

process trimm {
    input:
        tuple val(reads_label), path(reads)
    output:
        tuple val(reads_label ), path("out_R?_p.fq.gz")
    script:
    """
    trimmomatic PE $reads \
        out_R1_p.fq.gz out_R1_u.fq.gz \
        out_R2_p.fq.gz out_R2_u.fq.gz \
        ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 MINLEN:36
    """
}


workflow {
    main:
        input_reads = channel
            .fromFilePairs("${params.input_reads_folder}/*_{1,2}.fq") 
            
        initial_qc_result = run_qc('initital', input_reads)
        trimm_result = trimm(input_reads)
        trimmed_qc_result = run_qc('trimmed', trimm_result)

    publish:
        initial_qc = initial_qc_result
        trimmed_reads = trimm_result
        trimmed_qc = trimmed_qc_result

}

output {
    trimmed_reads {
        path 'trimmed_reads'
    }
    initial_qc {
        path 'initial_qc'
    }
    trimmed_qc{
        path 'trimmed_qc'
    }
}