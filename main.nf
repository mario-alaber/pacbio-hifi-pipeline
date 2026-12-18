// MODULES: ./modules

// Linear modules
include { PBMM2     } from './modules/pbmm2/main.nf'
include { HIPHASE   } from './modules/hiphase/main.nf'
include { STELLER   } from './modules/steller/main.nf'
include { PARAPHASE } from './modules/paraphase/main.nf'
include { VEP       } from './modules/vep/main.nf'

// Pangenome modules
include { GIRAFFE   } from './modules/giraffe/main.nf'
include { AUGMENT   } from './modules/augment/main.nf'
include { PACK      } from './modules/pack/main.nf'
include { CALL      } from './modules/call/main.nf'

// SUBWORKFLOWS: ./subworkflows
include { VC } from './subworkflows/vc.nf'

workflow {

    main:

    // Import reference FASTA and its associated index.
    if (!params.fasta)
        error "Reference FASTA must be specified with --fasta"

    def fasta = file(params.fasta, checkIfExists: true)
    def fai = file("${fasta}.fai", checkIfExists: true)

    ch_fasta = Channel.value(tuple(fasta, fai))

    // Publication channels. Unused targets remain empty.
    ch_align       = Channel.empty()
    ch_haplotagged = Channel.empty()
    ch_all_vcfs    = Channel.empty()
    ch_trgtspan    = Channel.empty()
    ch_vep         = Channel.empty()
    ch_paraphase   = Channel.empty()
    ch_graph       = Channel.empty()
    ch_intermed    = Channel.empty()

    // LINEAR PIPELINE
    if (params.linear) {

        // Import unaligned HiFi reads in BAM format.
        ch_read = Channel.fromPath(params.bam ?: "${params.datadir}/*.bam", checkIfExists: true)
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

        // VC groups VCFs and indexes by sample.
        VC(ch_align, ch_fasta)
        ch_raw_vcfs = VC.out.vcfs
        ch_trgtspan = VC.out.span

        // HiPhase requires at least one active variant caller.
        if (params.hiphase && (params.trgt || params.dv || params.pbsv)) {

            ch_hiphase = ch_align.join(ch_raw_vcfs)

            HIPHASE(ch_hiphase, ch_fasta)
            ch_haplotagged = HIPHASE.out.align
            ch_all_vcfs = HIPHASE.out.vari

            // sTELLeR requires haplotagged reads.
            if (params.steller) {

                ch_te = Channel.value(file(params.te, checkIfExists: true))

                STELLER(ch_haplotagged, ch_fasta, ch_te)
                ch_all_vcfs = ch_all_vcfs.mix(STELLER.out.vari)
            }

        } else {

            // Keep the original calls if phasing is disabled.
            ch_all_vcfs = ch_raw_vcfs
        }

        // Paraphase uses the original alignments.
        if (params.paraphase) {

            PARAPHASE(ch_align, ch_fasta)

            ch_all_vcfs = ch_all_vcfs.mix(PARAPHASE.out.vari)
            ch_paraphase = PARAPHASE.out.align.mix(PARAPHASE.out.json)
        }

        // Emit one (meta, vcf, tbi) tuple per variant file.
        ch_all_vcfs = ch_all_vcfs.flatMap { meta, vcfs, tbis ->
            def vcf_list = vcfs instanceof List ? vcfs : [vcfs]
            def tbi_list = tbis instanceof List ? tbis : [tbis]

            vcf_list.collect { vcf ->
                def tbi = tbi_list.find { it.name == "${vcf.name}.tbi" }
                if (!tbi)
                    error "Missing TBI index for ${vcf}"

                tuple(meta, vcf, tbi)
            }
        }

        // VEP does not need the TBI for sequential annotation.
        if (params.vep) {

            ch_vep_cache = Channel.value(
                file(params.vep_cache, checkIfExists: true)
            )

            VEP(
                ch_all_vcfs.map { meta, vcf, tbi -> tuple(meta, vcf) },
                ch_vep_cache
            )
            ch_vep = VEP.out
        }

    // PANGENOME PIPELINE
    } else {

        // Import unaligned FASTQ reads.
        ch_read = Channel.fromPath(params.fastq ?: "${params.datadir}/*.fastq", checkIfExists: true)
            .map { fastq -> tuple([id: fastq.baseName], fastq) }
            .view()

        // GBZ for mapping and a compatible packed graph for augmentation.
        ch_gbz = Channel.value(file(params.ref, checkIfExists: true))
        ch_pg  = Channel.value(file(params.pg, checkIfExists: true))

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

        // Optional intermediate files.
        if (params.intermediate) {

            ch_intermed = AUGMENT.out.aug
                .mix(AUGMENT.out.trans)
                .mix(
                    PACK.out.map { meta, pack, ref -> tuple(meta, pack) }
                )
        }
    }

    publish:

    alignment   = ch_align
    haplotagged = ch_haplotagged
    vcfs        = ch_all_vcfs
    trgtSpan    = ch_trgtspan
    vep         = ch_vep
    paraphase   = ch_paraphase
    graph       = ch_graph
    intermed    = ch_intermed
}

output {

    alignment   { path { item -> "${item[0].id}/alignment/" } }
    haplotagged { path { item -> "${item[0].id}/alignment/" } }
    vcfs        { path { item -> "${item[0].id}/vcfs/" } }
    trgtSpan    { path { item -> "${item[0].id}/trgt/" } }
    vep         { path { item -> "${item[0].id}/vcfs/annotated/" } }
    paraphase   { path { item -> "${item[0].id}/paraphase/" } }
    graph       { path { item -> "${item[0].id}/graph/" } }
    intermed    { path { item -> "${item[0].id}/intermediate/" } }
}
