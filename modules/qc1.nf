process QC1 {

    tag "${meta.id}"

    conda "${projectDir}/envs/samtools.yml"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.txt"), emit: txt

    script:

    """
    samtools stats ${bam} > ${meta.id}.raw.stats.txt
    """
}