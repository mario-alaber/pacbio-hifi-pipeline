include { UBAM_QC  } from '../modules/ubam_qc/main.nf'
include { ALIGN_QC } from '../modules/align_qc/main.nf'
include { VCF_QC   } from '../modules/vcf_qc/main.nf'
include { MULTIQC  } from '../modules/multiqc/main.nf'

workflow QC {

    take:

    ubam
    align
    bed
    vcfs

    main:

    // Samtools stats on ubams
    UBAM_QC(ubam)

    // Alignment analysis with Samtools and Mosdepth
    ch_bed = Channel.value(file(params.bed_reg))

    ALIGN_QC(align, ch_bed)

    // Test with bcftools of all vcfs
    VCF_QC(vcfs)

    // Generate a tuple with all txt without meta.
    ch_multiqc = UBAM_QC.out.txt
        .mix(
            ALIGN_QC.out.samtools,
            ALIGN_QC.out.mosdepth,
            VCF_QC.out.txt
        )
        .map { meta, files -> files }
        .flatten()
        .collect()

    MULTIQC(ch_multiqc)

    emit:

    multiqcReport = MULTIQC.out.report
    multiqcData = MULTIQC.out.data

    ubam = UBAM_QC.out.txt
    align = ALIGN_QC.out.samtools.mix(ALIGN_QC.out.mosdepth)
    vcf = VCF_QC.out.txt
}