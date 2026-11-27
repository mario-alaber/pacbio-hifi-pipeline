process HIPHASE {

    conda "${projectDir}/envs/hiphase.yml"

    input:
    tuple val(meta), path(bam), path(bai), path(vcfs), path(tbis)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta),
        path("*.haplotagged.bam"),
        path("*.haplotagged.bam.bai"),
        emit: align

    tuple val(meta),
        path("*.phased.vcf.gz"),
        path("*.phased.vcf.gz.tbi"),
        emit: vari

    script:
    //Lista todos los argumentos para la función hiphase de manera que para cada vcf que encuentre en vcfs = [vcf1, vcf2...] genere un "--vcf vcf --output-vcf prefix.phased.vcf.gz"
    def vcf_args = vcfs.collect { vcf ->
        def prefix = vcf.name.replace('.vcf.gz', '')
        "--vcf ${vcf} --output-vcf ${prefix}.phased.vcf.gz"
    }.join(' ')

    """
    hiphase \
        --bam ${bam} \
        --reference ${fasta} \
        ${vcf_args} \
        --output-bam ${bam.baseName}.haplotagged.bam \
        --threads ${task.cpus}
    """
}