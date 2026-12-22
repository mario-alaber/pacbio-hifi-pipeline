include { TRGT        } from '../modules/trgt/main.nf'
include { DEEPVARIANT } from '../modules/deepvariant/main.nf'
include { PBSV        } from '../modules/pbsv/main.nf'

workflow LINEAR_VC {

    take:

    align
    fasta

    main:

    ch_vcfs = Channel.empty()

    // Variant calling for tandem repeats. Apart from the variants, it also has spanning bam as an output.
    if (params.trgt) {
        
        ch_bed_trgt = Channel.value(file(params.bed_trgt))

        TRGT(align, fasta, ch_bed_trgt)
        ch_vcfs = ch_vcfs.mix(TRGT.out.vari)
    }

    // Variant calling SNVs and indels. Runs on docker.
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

    vcfs = ch_vcfs.groupTuple()
    span = TRGT.out.span
}