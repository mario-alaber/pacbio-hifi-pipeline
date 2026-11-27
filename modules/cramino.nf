process CRAMINO {

    tag "${meta.id}"

    conda "${projectDir}/envs/cramino.yml"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta),
        path("*.cramino.json"),
        emit: json

    script:
    //Detecta si el bam está faseado o no para generar los argumentos para la función cramino
    def phased = bam.name.contains('.haplotagged.')
    def mode = phased ? '--phased' : ''
    def suffix = phased ? 'phased' : 'unphased'

    """
    cramino \
        --threads ${task.cpus} \
        ${mode} \
        --format json \
        ${bam} \
        > ${meta.id}.${suffix}.cramino.json
    """
}