process SAMTOOLS_FAI {

    conda "${projectDir}/envs/samtools.yml"

    input:
    path fasta

    output:
    tuple path("${fasta.name}"), path("${fasta.name}.fai"), emit: ref

    script:
    """
    samtools faidx ${fasta}
    """
}