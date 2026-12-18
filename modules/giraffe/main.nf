process GIRAFFE {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(read)
    path ref

    output:
    tuple val(meta), path("*.gam"), path("*.gam.gai")

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    vg giraffe \\
        ${args} \\
        -Z ${ref} \\
        -f ${read} \\
        -t ${task.cpus} \\
        > ${prefix}.raw.gam

    vg gamsort \\
        ${args2} \\
        ${prefix}.raw.gam \\
        -i ${prefix}.gam.gai \\
        > ${prefix}.gam

    rm ${prefix}.raw.gam
    """
}
