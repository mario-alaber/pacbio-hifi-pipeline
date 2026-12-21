process ALIGN_QC {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    path(bed)

    output:
    tuple val(meta), path("*.aligned.*.txt"), emit: samtools
    tuple val(meta), path("*.mosdepth.*"), emit: mosdepth
    tuple val(meta), path("*.regions.bed.gz*"), emit: regions
    tuple val(meta), path("*.thresholds.bed.gz*"), emit: thresholds

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    samtools flagstat ${bam} > ${prefix}.aligned.flagstat.txt
    samtools stats ${bam} > ${prefix}.aligned.stats.txt
    samtools idxstats ${bam} > ${prefix}.aligned.idxstats.txt

    MOSDEPTH_PRECISION=8 mosdepth \\
        --threads ${task.cpus} \\
        --by ${bed} \\
        ${args} \\
        ${prefix} \\
        ${bam}
    """
}