process VEP {

    tag "${meta.id} - ${vcf.name}"

    conda "${projectDir}/envs/vep.yml"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.vep.vcf"), emit: vari, optional: true

    script:
    //El prefijo acepta tanto .vcf como .vcf.gz
    def prefix = vcf.name.replaceFirst(/\.vcf(\.gz)?$/, '')

    """
    vep \
        --input_file ${vcf} \
        --output_file ${prefix}.vep.vcf \
        --format vcf \
        --vcf \
        --cache \
        --offline \
        --species homo_sapiens \
        --assembly GRCh38 \
        --dir_cache ${params.vep_cache} \
        --force_overwrite
    """
}