process PACK {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(gam), path(ref)

    output:
    tuple val(meta), path("*.pack"), path(ref)

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    vg pack \\
        ${args} \\
        -x ${ref} \\
        -g ${gam} \\
        -o ${prefix}.pack \\
        -t ${task.cpus}
    """
}
