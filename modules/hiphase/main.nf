process HIPHASE {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai), path(vcfs), path(tbis)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("*.haplotagged.bam"), path("*.haplotagged.bam.bai"), emit: align
    tuple val(meta), path("*.vcf.gz", arity: '1..*'), path("*.vcf.gz.tbi", arity: '1..*'), emit: vari

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    def vcf_args = vcfs.collect { vcf ->
        def name = vcf.name.replace('.vcf.gz', '')
        "--vcf ${vcf} --output-vcf ${name}.phased.vcf.gz"
    }.join(' ')

    """
    hiphase \\
        ${args} \\
        --threads ${task.cpus} \\
        --bam ${bam} \\
        --reference ${fasta} \\
        ${vcf_args} \\
        --output-bam ${prefix}.haplotagged.bam
    """
}