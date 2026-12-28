include { TRGT        } from '../modules/trgt/main.nf'
include { TRANNOTATE  } from '../modules/trannotate/main.nf'
include { DEEPVARIANT } from '../modules/deepvariant/main.nf'
include { PBSV        } from '../modules/pbsv/main.nf'

workflow LINEAR_VC {

    take:

    align
    fasta

    main:

    ch_vcfs = channel.empty()
    ch_trannotate = channel.empty()

    // Variant calling for tandem repeats.
    if (params.trgt) {

        ch_bed_trgt = channel.value(file(params.bed_trgt))
        TRGT(align, fasta, ch_bed_trgt)
        ch_vcfs = ch_vcfs.mix(TRGT.out.vari)

        // Clinical annotation of tandem repeats.
        if (params.trannotate) {

            ch_strchive = channel.value(file(params.strchive))
            TRANNOTATE(TRGT.out.vari, ch_strchive)
            ch_trannotate = TRANNOTATE.out
        }
    }
    // Variant calling SNVs and indels.
    if (params.dv) {

        DEEPVARIANT(align, fasta)
        ch_vcfs = ch_vcfs.mix(DEEPVARIANT.out.vari)
    }

    // Variant calling SVs.
    if (params.pbsv) {

        PBSV(align, fasta)
        ch_vcfs = ch_vcfs.mix(PBSV.out.vari)
    }

    emit:

    vcfs       = ch_vcfs.groupTuple()
    span       = TRGT.out.span
    trannotate = ch_trannotate
}