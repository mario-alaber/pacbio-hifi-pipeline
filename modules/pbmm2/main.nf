process PBMM2 {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("*.bam"), path("*.bam.bai")

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    """
    pbmm2 align \
        ${fasta} \
        ${bam} \
        ${meta.id}.aligned.bam \
        --sort \
        --num-threads ${task.cpus} \
        ${args}
    """
}