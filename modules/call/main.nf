process CALL {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(pack), path(ref)
    val ref_path
    tuple path(fasta), path(fai)

    output:
    tuple val(meta), path("*.norm.vcf.gz"), path("*.norm.vcf.gz.tbi")

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.vg"
    def contig = ref_path.split('#')[2]

    """
    vg call ${ref} \\
        -k ${pack} \\
        -p "${ref_path}" \\
        -s ${meta.id} \\
        -t ${task.cpus} \\
        ${args} \\
        | bcftools annotate --rename-chrs <(printf '${contig}\\t${ref_path}\\n') -Ou \\
        | bcftools norm -f ${fasta} -c e -m -any -Ou \\
        | bcftools view -f PASS -i 'GT="alt"' -Ou \\
        | bcftools sort -Oz -o ${prefix}.norm.vcf.gz

    bcftools index -t ${prefix}.norm.vcf.gz
    """
}