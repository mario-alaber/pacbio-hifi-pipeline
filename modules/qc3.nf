process QC3 {

    tag "${meta.id} - ${vcf.name}"

    conda "${projectDir}/envs/qc3.yml"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.txt"), emit: txt

    script:
    def prefix = vcf.name.replaceFirst(/\.vcf(\.gz)?$/, '')

    """
    bcftools stats -s - ${vcf} > ${prefix}.txt
    """
}