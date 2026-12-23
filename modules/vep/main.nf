process VEP {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf)
    path cache
    tuple path(clinvar), path(clinvar_tbi)

    output:
    tuple val(meta), path("*.vep.vcf")

    when:
    task.ext.when == null || task.ext.when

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
        --custom file=${clinvar},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN \\
        --force_overwrite \\
        ${args}
    """
}