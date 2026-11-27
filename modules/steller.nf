process STELLER {

    tag "${meta.id}"

    conda "${projectDir}/envs/steller.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)
    path(te)

    output:
    tuple val(meta),
          path("*.vcf"),
          emit: vari

    script:

    """
    python ${projectDir}/tools/sTELLeR/steller/steller.py \\
        -b ${bam} \\
        -R ${fasta} \\
        -tf ${te} \\
        -s pb \\
        -o ${meta.id}.steller \\
    """
}