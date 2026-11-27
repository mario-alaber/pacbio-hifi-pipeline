process MULTIQC {

    conda "${projectDir}/envs/multiqc.yml"

    input:
    path(qc_files)

    output:
    path("multiqc_report.html"), emit: report
    path("multiqc_report_data"), emit: data

    script:
    """
    multiqc . \
        --config ${projectDir}/multiqc_config.yml \
        --outdir . \
        --filename multiqc_report.html \
        --force
    """
}