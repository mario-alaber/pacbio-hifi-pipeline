process PBSV {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi"), emit: vari
    tuple val(meta), path("*.svsig.gz"), emit: sign

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.pbsv"

    """
    pbsv discover ${args} ${bam} ${prefix}.svsig.gz

    pbsv call ${args2} ${fasta} ${prefix}.svsig.gz ${prefix}.vcf

    bgzip ${prefix}.vcf

    tabix -p vcf ${prefix}.vcf.gz
    """
}