process PBSV {

    tag "${meta.id}"

    conda "${projectDir}/envs/pbsv.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)

    output:
    tuple val(meta),
          path("*.vcf.gz"),
          path("*.vcf.gz.tbi"),
          emit: vari
    tuple val(meta), path("*.svsig.gz"), emit: sign

    script:
    def prefix = "${meta.id}.pbsv"

    """
    pbsv discover ${bam} ${prefix}.svsig.gz

    pbsv call --ccs ${fasta} ${prefix}.svsig.gz ${prefix}.vcf

    bgzip ${prefix}.vcf

    tabix -p vcf ${prefix}.vcf.gz
    """
}