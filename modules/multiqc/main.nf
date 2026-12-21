process MULTIQC {

    conda "${moduleDir}/environment.yml"
    cache false

    input:
    path(qc_files)

    output:
    path("*.html"), emit: report
    path("*_data"), emit: data

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "multiqc_report"

    """
    multiqc . \\
        --outdir . \\
        --filename ${prefix}.html \\
        ${args}
    """
}