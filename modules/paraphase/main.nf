process PARAPHASE {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta),
        path("results/*_paraphase_vcfs/*.vcf.gz", arity: '0..*'),
        path("results/*_paraphase_vcfs/*.vcf.gz.tbi", arity: '0..*'),
        emit: vari
    tuple val(meta), path("results/*.paraphase.bam"), path("results/*.paraphase.bam.bai"), emit: align
    tuple val(meta), path("results/*.paraphase.json"), emit: json

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    paraphase \\
        -b ${bam} \\
        -r ${fasta} \\
        -p ${prefix} \\
        -o results \\
        -t ${task.cpus} \\
        ${args}

    for vcf in results/*_paraphase_vcfs/*.vcf; do
        [ -f "\$vcf" ] || continue
        bcftools sort "\$vcf" -Oz -o "\$vcf.gz"
        bcftools index -t "\$vcf.gz"
    done
    """
}
