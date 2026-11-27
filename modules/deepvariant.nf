process DEEPVARIANT {

    tag "${meta.id}"

    container 'google/deepvariant:1.10.0'

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta),
          path("*.vcf.gz"),
          path("*.vcf.gz.tbi"),
          emit: vari

    script:
    def prefix = "${meta.id}.deepvariant"

    """
    /opt/deepvariant/bin/run_deepvariant \
        --model_type=PACBIO \
        --ref=${fasta} \
        --reads=${bam} \
        --output_vcf=${prefix}.vcf.gz \
        --num_shards=${task.cpus}
    """
}