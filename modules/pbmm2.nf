process PBMM2 {

    tag "${meta.id}"

    conda "${projectDir}/envs/pbmm2.yml"

    input:
    tuple val(meta), path(bam)
    path fasta

    output:
    tuple val(meta), path("*.bam"), path("*.bam.bai"), emit: align

    script:

    """
    pbmm2 align \
        $fasta \
        $bam \
        ${meta.id}.aligned.bam \
        --preset HIFI \
        --sort \
        --num-threads ${task.cpus}
    """
}