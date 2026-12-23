process TRGT {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)
    path bed

    output:
    tuple val(meta),
          path("${meta.id}.trgt.vcf.gz"),
          path("${meta.id}.trgt.vcf.gz.tbi"),
          emit: vari
    tuple val(meta), path("*.spanning.bam"), emit: span

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}.trgt"
    def args = task.ext.args ?: ''

    """
    trgt genotype \\
        -r ${bam} \\
        -g ${fasta} \\
        -b ${bed} \\
        -o ${prefix}.raw \\
        ${args} \\
        --threads ${task.cpus}

    bcftools sort ${prefix}.raw.vcf.gz -Oz -o ${prefix}.vcf.gz

    bcftools index -t ${prefix}.vcf.gz
    """
}