// MODULES: ./modules

include { VEP       } from './modules/vep/main.nf'

// Linear modules
include { PBMM2     } from './modules/pbmm2/main.nf'
include { HIPHASE   } from './modules/hiphase/main.nf'
include { STELLER   } from './modules/steller/main.nf'
include { PARAPHASE } from './modules/paraphase/main.nf'

// Pangenome modules
include { GIRAFFE   } from './modules/giraffe/main.nf'
include { AUGMENT   } from './modules/augment/main.nf'
include { PACK      } from './modules/pack/main.nf'
include { CALL      } from './modules/call/main.nf'

// SUBWORKFLOWS: ./subworkflows
include { LINEAR_VC } from './subworkflows/linear_vc.nf'
include { QC        } from './subworkflows/qc.nf'

workflow {

    main:

    // Import reference FASTA and its associated index.
    if (!params.fasta)
        error "Reference FASTA must be specified with --fasta"

    def fasta = file(params.fasta, checkIfExists: true)
    def fai = file("${fasta}.fai", checkIfExists: true)

    ch_fasta = channel.value(tuple(fasta, fai))

    // Publication channels (unused channels remain empty).
    ch_align      = channel.empty()
    ch_hbam       = channel.empty()
    ch_all_vcfs   = channel.empty()
    ch_trgtspan   = channel.empty()
    ch_trannotate = channel.empty()
    ch_paraphase  = channel.empty()
    ch_vep        = channel.empty()
    ch_qc         = channel.empty()
    ch_graph      = channel.empty()

    // LINEAR PIPELINE
    if (params.linear) {

        // Import unaligned HiFi reads in BAM format.
        ch_read = channel.fromPath(params.bam ?: "${params.datadir}/*.bam", checkIfExists: true)
            .map { bam ->
                def meta = [
                    // The id will be the name of the sample ignoring the '.targeted'.
                    id: bam.baseName.replaceFirst(/\.targeted$/, ''),
                    // '.targeted' -> PureTarget (true); '' -> WGS (false)
                    targeted: bam.baseName.endsWith('.targeted')
                ]
                tuple(meta, bam)
            }
            .view()

        PBMM2(ch_read, ch_fasta)
        ch_align = PBMM2.out

        // VC with TRGT, DeepVariant and PBSV.
        LINEAR_VC(ch_align, ch_fasta)
        ch_raw_vcfs = LINEAR_VC.out.vcfs
        ch_trgtspan = LINEAR_VC.out.span
        ch_trannotate = LINEAR_VC.out.trannotate

        // HiPhase requires at least one active variant caller.
        if (params.hiphase && (params.trgt || params.dv || params.pbsv)) {

            ch_hiphase = ch_align.join(ch_raw_vcfs)

            HIPHASE(ch_hiphase, ch_fasta)

            ch_hbam = HIPHASE.out.align

            // Emit one (meta, vcf, tbi) tuple per variant file.
            ch_all_vcfs = HIPHASE.out.vari.flatMap { meta, vcfs, tbis ->
                vcfs.collect { vcf ->
                    tuple(meta, vcf, tbis.find { tbi -> tbi.name == "${vcf.name}.tbi" })
                }
            }

            // sTELLeR requires haplotagged reads.
            if (params.steller) {

                ch_te = channel.value(file(params.te, checkIfExists: true))

                STELLER(ch_hbam, ch_fasta, ch_te)
                ch_all_vcfs = ch_all_vcfs.mix(STELLER.out.vari)
            }

        } else {

            // Keep the original calls if phasing is disabled.
            ch_all_vcfs = ch_raw_vcfs
        }

        // Paraphase uses the original alignments.
        if (params.paraphase) {

            PARAPHASE(ch_align, ch_fasta)

            // Emit one (meta, vcf, tbi) tuple per variant file.
            ch_all_vcfs = ch_all_vcfs.mix(
                PARAPHASE.out.vari.flatMap { meta, vcfs, tbis ->
                    vcfs.collect { vcf ->
                        tuple(meta, vcf, tbis.find { tbi -> tbi.name == "${vcf.name}.tbi" })
                    }
                }
            )

            ch_paraphase = PARAPHASE.out.align.mix(PARAPHASE.out.json)
        }

        ch_all_vcfs.view()

        if (params.qc) {
            
            ch_vcfs_qc = ch_all_vcfs.map { meta, vcf, tbi -> tuple(meta, vcf) }

            QC(ch_read, ch_align, params.bed_reg, ch_vcfs_qc)

            ch_qc = QC.out.multiqcReport.mix(QC.out.multiqcData)
        }

    // PANGENOME PIPELINE
    } else {

        // Import unaligned FASTQ reads.
        ch_read = channel.fromPath(params.fastq ?: "${params.datadir}/*.fastq", checkIfExists: true)
            .map { fastq -> tuple([id: fastq.baseName], fastq) }
            .view()

        // GBZ for mapping and a compatible packed graph for augmentation.
        ch_gbz = channel.value(file(params.ref, checkIfExists: true))
        ch_pg  = channel.value(file(params.pg, checkIfExists: true))

        GIRAFFE(ch_read, ch_gbz)
        ch_align = GIRAFFE.out

        // Keep the original GAM index for publication.
        AUGMENT(
            ch_align.map { meta, gam, gai -> tuple(meta, gam) },
            ch_pg
        )
        ch_graph = AUGMENT.out.gfa

        PACK(AUGMENT.out.aug)

        CALL(PACK.out, params.ref_path, ch_fasta)
        ch_all_vcfs = CALL.out
    }

    if (params.vep) {

        ch_vep_cache = channel.value(
            file(params.vep_cache, checkIfExists: true)
        )

        ch_clinvar = channel.value(
            tuple(
                file(params.clinvar, checkIfExists: true),
                file("${params.clinvar}.tbi", checkIfExists: true)
            )
        )

        VEP(
            ch_all_vcfs.map { meta, vcf, tbi -> tuple(meta, vcf) },
            ch_vep_cache,
            ch_clinvar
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
    qc          { path { item -> "qc/" } }
    graph       { path { item -> "${item[0].id}/graph/" } }
}
