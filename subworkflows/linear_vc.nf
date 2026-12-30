include { TRGT        } from '../modules/trgt/main.nf'
include { TRANNOTATE  } from '../modules/trannotate/main.nf'
include { DEEPVARIANT } from '../modules/deepvariant/main.nf'
include { PBSV        } from '../modules/pbsv/main.nf'

workflow LINEAR_VC {
    take:
    align
    fasta

    main:
    ch_vcfs       = channel.empty()
    ch_span       = channel.empty()
    ch_trannotate = channel.empty()

    if (params.trgt.toString().toLowerCase() == 'true') {
        ch_bed_trgt = channel.value(file(params.bed_trgt, checkIfExists: true))
        TRGT(align, fasta, ch_bed_trgt)
        ch_vcfs = ch_vcfs.mix(TRGT.out.vari)
        ch_span = TRGT.out.span

        if (params.trannotate.toString().toLowerCase() == 'true') {
            ch_strchive = channel.value(file(params.strchive, checkIfExists: true))
            TRANNOTATE(TRGT.out.vari, ch_strchive)
            ch_trannotate = TRANNOTATE.out.annotated
        }
    }

    if (params.dv.toString().toLowerCase() == 'true') {
        DEEPVARIANT(align, fasta)
        ch_vcfs = ch_vcfs.mix(DEEPVARIANT.out.vari)
    }

    if (params.pbsv.toString().toLowerCase() == 'true') {
        PBSV(align, fasta)
        ch_vcfs = ch_vcfs.mix(PBSV.out.vari)
    }

    emit:
    vcfs       = ch_vcfs
    span       = ch_span
    trannotate = ch_trannotate
}
