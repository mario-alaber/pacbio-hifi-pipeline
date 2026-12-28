process TRANNOTATE {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path strchive

    output:
    tuple val(meta), path("*.trannotate.vcf.gz"), path("*.trannotate.vcf.gz.tbi"), emit: annotated

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}.trannotate"

    """
    set -o pipefail

    gzip -cdf ${strchive} | grep -v '^#' | cut -f1-4 | \\
        sort -k1,1 -k2,2n | bgzip > clinical.bed.gz

    tabix -p bed clinical.bed.gz

    echo '##INFO=<ID=STRCHIVE,Number=.,Type=String,Description="Overlapping STRchive loci">' > header.txt

    bcftools annotate \\
        -a clinical.bed.gz -h header.txt \\
        -c CHROM,FROM,TO,STRCHIVE \\
        -l STRCHIVE:unique \\
        -Oz -o ${prefix}.vcf.gz ${vcf}

    bcftools index -t ${prefix}.vcf.gz
    """
}