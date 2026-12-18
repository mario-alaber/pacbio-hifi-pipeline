process AUGMENT {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gam)
    path pg

    output:
    tuple val(meta), path("*.aug.gam"), path("*.aug.pg"), emit: aug
    tuple val(meta), path("*.aug.gfa"), emit: gfa
    tuple val(meta), path("*.trans.json"), emit: trans

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    vg augment ${pg} ${gam} \\
        -t ${task.cpus} \\
        ${args} \\
        -Z ${prefix}.trans \\
        -A ${prefix}.aug.gam \\
        > ${prefix}.aug.pg

    vg convert -f ${prefix}.aug.pg > ${prefix}.aug.gfa
    vg view -Zj ${prefix}.trans > ${prefix}.trans.json
    """
}
