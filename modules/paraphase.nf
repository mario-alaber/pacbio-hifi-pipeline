process PARAPHASE {

    tag "${meta.id}"

    conda "${projectDir}/envs/paraphase.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("results/*_paraphase_vcfs/*.vcf", arity: '0..*'), emit: vari
    tuple val(meta), path("results/*.paraphase.bam"), path("results/*.paraphase.bam.bai"), emit: align
    tuple val(meta), path("results/*.paraphase.json"), emit: json

    script:
    def targeted = meta.targeted ? '--targeted' : ''

    """
    paraphase \\
        -b ${bam} \\
        -r ${fasta} \\
        -p ${meta.id} \\
        -o results \\
        -t ${task.cpus} \\
        ${targeted}
    """
}