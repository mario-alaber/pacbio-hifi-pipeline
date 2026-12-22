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
    def single_path = ref_path.contains('#')
    def ref_args = single_path ? "-p '${ref_path}'" : "-S '${ref_path}'"
    def contig = single_path ? ref_path.split('#')[2] : ''
    def rename = single_path ? "| bcftools annotate --rename-chrs <(printf '%s\\t%s\\n' '${contig}' '${ref_path}') -Ou" : ''
    """
    set -o pipefail

    vg call ${ref} \\
        -k ${pack} \\
        ${ref_args} \\
        -s ${meta.id} \\
        -t ${task.cpus} \\
        ${args} \\
        ${rename} \\
        | bcftools norm -f ${fasta} -c e -m -any -Ou \\
        | bcftools view -f PASS -i 'GT="alt"' -Ou \\
        | bcftools sort -Oz -o ${prefix}.norm.vcf.gz

    bcftools index -t ${prefix}.norm.vcf.gz
    """
}
