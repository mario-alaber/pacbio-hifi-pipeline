process VEP {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path cache

    output:
    tuple val(meta), path("*.vep.vcf")

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: vcf.name.replaceFirst(/\.vcf(\.gz)?$/, '')

    """
    vep \\
        --input_file ${vcf} \\
        --output_file ${prefix}.vep.vcf \\
        --format vcf \\
        --vcf \\
        --cache \\
        --dir_cache ${cache} \\
        --force_overwrite \\
        ${args}
    """
}