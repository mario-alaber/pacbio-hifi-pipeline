process QC2 {

    tag "${meta.id}"

    conda "${projectDir}/envs/qc2.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    path (bed)

    output:
    tuple val(meta), path("*.txt"), emit: txt

    script:

    """
    samtools flagstat ${bam} > ${meta.id}.aligned.flagstat.txt
    samtools stats ${bam} > ${meta.id}.aligned.stats.txt
    samtools idxstats ${bam} > ${meta.id}.aligned.idxstats.txt

    mosdepth \\
        --threads ${task.cpus} \\
        --no-per-base \\
        --by ${bed} \\
        --thresholds 1,10,20,30 \\
        ${meta.id} \\
        ${bam}
    """
}