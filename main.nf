// Modules and subworkflows.
include { VEP       } from './modules/vep/main.nf'
include { PBMM2     } from './modules/pbmm2/main.nf'
include { HIPHASE   } from './modules/hiphase/main.nf'
include { STELLER   } from './modules/steller/main.nf'
include { PARAPHASE } from './modules/paraphase/main.nf'
include { GIRAFFE   } from './modules/giraffe/main.nf'
include { AUGMENT   } from './modules/augment/main.nf'
include { PACK      } from './modules/pack/main.nf'
include { CALL      } from './modules/call/main.nf'
include { LINEAR_VC } from './subworkflows/linear_vc.nf'
include { QC        } from './subworkflows/qc.nf'

workflow {
    main:

    if (params.linear) {
        if (params.trannotate && !params.trgt)
            error 'TRANNOTATE requires TRGT.'
        if (params.hiphase && !(params.trgt || params.dv || params.pbsv))
            error 'HIPHASE requires a variant caller.'
        if (params.steller && !params.hiphase)
            error 'STELLER requires HIPHASE.'
    }

    def fasta = file(params.fasta, checkIfExists: true)
    def fai   = file("${fasta}.fai", checkIfExists: true)
    ch_fasta  = channel.value(tuple(fasta, fai))

    // Unused publication channels remain empty.
    ch_align      = channel.empty()
    ch_hbam       = channel.empty()
    ch_all_vcfs   = channel.empty()
    ch_trgtspan   = channel.empty()
    ch_trannotate = channel.empty()
    ch_paraphase  = channel.empty()
    ch_vep        = channel.empty()
    ch_qc         = channel.empty()
    ch_graph      = channel.empty()

    // LINEAR WORKFLOW
    if (params.linear) {
        ch_read = channel.fromPath(params.bam ?: "${params.datadir}/*.bam", checkIfExists: true)
            .map { bam ->
                def meta = [
                    id: bam.baseName.replaceFirst(/\.targeted$/, ''),
                    targeted: bam.baseName.endsWith('.targeted')
                ]
                tuple(meta, bam)
            }

        PBMM2(ch_read, ch_fasta)
        ch_align = PBMM2.out

        LINEAR_VC(ch_align, ch_fasta)
        ch_raw_vcfs = LINEAR_VC.out.vcfs
        ch_trgtspan = LINEAR_VC.out.span
        ch_trannotate = LINEAR_VC.out.trannotate

        // Group the VCFs only when joint phasing requires it.
        if (params.hiphase) {
            ch_hiphase = ch_align.join(ch_raw_vcfs.groupTuple())
            HIPHASE(ch_hiphase, ch_fasta)
            ch_hbam = HIPHASE.out.align

            ch_all_vcfs = HIPHASE.out.vari.flatMap { meta, vcfs, tbis ->
                vcfs.collect { vcf ->
                    tuple(meta, vcf, tbis.find { tbi -> tbi.name == "${vcf.name}.tbi" })
                }
            }

            if (params.steller) {
                ch_te = channel.value(file(params.te, checkIfExists: true))
                STELLER(ch_hbam, ch_fasta, ch_te)
                ch_all_vcfs = ch_all_vcfs.mix(STELLER.out.vari)
            }
        } else {
            ch_all_vcfs = ch_raw_vcfs
        }

        if (params.paraphase) {
            PARAPHASE(ch_align, ch_fasta)
            ch_all_vcfs = ch_all_vcfs.mix(
                PARAPHASE.out.vari.flatMap { meta, vcfs, tbis ->
                    vcfs.collect { vcf ->
                        tuple(meta, vcf, tbis.find { tbi -> tbi.name == "${vcf.name}.tbi" })
                    }
                }
            )
            ch_paraphase = PARAPHASE.out.align.mix(PARAPHASE.out.json)
        }

        if (params.qc) {
            ch_vcfs_qc = ch_all_vcfs.map { meta, vcf, _tbi -> tuple(meta, vcf) }
            QC(ch_read, ch_align, ch_vcfs_qc)
            ch_qc = QC.out.multiqcReport.mix(QC.out.multiqcData)
        }

    // PANGENOME WORKFLOW
    } else {
        ch_gbz = channel.value(tuple(
            file(params.ref),
            file(params.dist),
            file(params.min),
            file(params.zipcodes)
        ))

        ch_pg = channel.value(file(params.pg))

        ch_read = channel.fromPath(params.fastq ?: "${params.datadir}/*.{fastq,fq,fastq.gz,fq.gz}", checkIfExists: true)
            .map { fastq -> tuple([id: fastq.name.replaceFirst(/\.(fastq|fq)(\.gz)?$/, '')], fastq) }

        GIRAFFE(ch_read, ch_gbz)
        ch_align = GIRAFFE.out
        AUGMENT(ch_align.map { meta, gam, _gai -> tuple(meta, gam) }, ch_pg)
        ch_graph = AUGMENT.out.gfa
        PACK(AUGMENT.out.aug)
        CALL(PACK.out, params.ref_path, ch_fasta)
        ch_all_vcfs = CALL.out
    }

    if (params.vep) {
        def vep_cache = file(params.vep_cache, checkIfExists: true)
        def clinvar = file(params.clinvar, checkIfExists: true)
        def clinvar_tbi = file("${clinvar}.tbi", checkIfExists: true)

        VEP(
            ch_all_vcfs.map { meta, vcf, _tbi -> tuple(meta, vcf) },
            channel.value(vep_cache),
            channel.value(tuple(clinvar, clinvar_tbi))
        )
        ch_vep = VEP.out
    }

    publish:
    alignment   = ch_align
    haplotagged = ch_hbam
    vcfs        = ch_all_vcfs
    trgtSpan    = ch_trgtspan
    trannotate  = ch_trannotate
    paraphase   = ch_paraphase
    vep         = ch_vep
    qc          = ch_qc
    graph       = ch_graph
}

output {
    alignment   { path { item -> "${item[0].id}/alignment/" } }
    haplotagged { path { item -> "${item[0].id}/alignment/" } }
    vcfs        { path { item -> "${item[0].id}/vcfs/" } }
    trgtSpan    { path { item -> "${item[0].id}/trgt/" } }
    trannotate  { path { item -> "${item[0].id}/vcfs/annotated/trannotate/" } }
    paraphase   { path { item -> "${item[0].id}/paraphase/" } }
    vep         { path { item -> "${item[0].id}/vcfs/annotated/vep/" } }
    qc          { path { _item -> "qc/" } }
    graph       { path { item -> "${item[0].id}/graph/" } }
}
