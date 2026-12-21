process VCF_QC {

    tag "${meta.id} - ${vcf.name}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.txt"), emit: txt

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: vcf.name.replaceFirst(/\.vcf(\.gz)?$/, '')

    """
    bcftools stats ${args} ${vcf} > ${prefix}.stats.txt
    """
}