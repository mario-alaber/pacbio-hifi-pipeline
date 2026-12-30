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

// Validate booleans explicitly (including CLI strings such as "false").
def booleanParam(value, name) {
    def text = value == null ? '' : value.toString().toLowerCase()
    if (!(text in ['true', 'false']))
        error "--${name} must be true or false."
    return text == 'true'
}

// Fail before launching tasks if a required resource is missing.
def requiredFile(value, name) {
    if (!value)
        error "Missing required input: --${name}"
    return file(value, checkIfExists: true)
}

workflow {
    main:

    def linear     = booleanParam(params.linear, 'linear')
    def trgt       = booleanParam(params.trgt, 'trgt')
    def dv         = booleanParam(params.dv, 'dv')
    def pbsv       = booleanParam(params.pbsv, 'pbsv')
    def hiphase    = booleanParam(params.hiphase, 'hiphase')
    def steller    = booleanParam(params.steller, 'steller')
    def paraphase  = booleanParam(params.paraphase, 'paraphase')
    def trannotate = booleanParam(params.trannotate, 'trannotate')
    def qc         = booleanParam(params.qc, 'qc')
    def vep        = booleanParam(params.vep, 'vep')
    def callers    = trgt || dv || pbsv

    // Validate the selected analysis and only its required files.
    if (linear) {
        if (!params.bam && !params.datadir)
            error 'Linear mode requires --bam or --datadir.'
        if (trannotate && !trgt)
            error 'TRANNOTATE requires --trgt true.'
        if (hiphase && !callers)
            error 'HIPHASE requires at least one of TRGT, DeepVariant or PBSV.'
        if (steller && !hiphase)
            error 'STELLER requires --hiphase true.'
        if (dv && !workflow.containerEngine)
            error 'DeepVariant requires an enabled container engine (e.g. -with-docker).'
        if (vep && !callers && !paraphase)
            error 'VEP requires a variant caller in linear mode.'
        if (trgt)
            requiredFile(params.bed_trgt, 'bed_trgt')
        if (trannotate)
            requiredFile(params.strchive, 'strchive')
        if (steller) {
            requiredFile(params.te, 'te')
            file("${projectDir}/tools/sTELLeR/steller/steller.py", checkIfExists: true)
        }
        if (qc)
            requiredFile(params.bed_reg, 'bed_reg')
    } else {
        if (!params.fastq && !params.datadir)
            error 'Pangenome mode requires --fastq or --datadir.'
        if (qc || trannotate || hiphase || steller || paraphase || dv || trgt)
            error 'QC, TRANNOTATE, HIPHASE, STELLER, PARAPHASE, DeepVariant and TRGT are only available in linear mode.'
        if (!params.ref_path)
            error 'Pangenome mode requires --ref_path.'
    }

    def fasta = requiredFile(params.fasta, 'fasta')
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

    def vep_cache = vep ? requiredFile(params.vep_cache, 'vep_cache') : null
    def clinvar = vep ? requiredFile(params.clinvar, 'clinvar') : null
    def clinvar_tbi = vep ? file("${clinvar}.tbi", checkIfExists: true) : null

    // LINEAR WORKFLOW
    if (linear) {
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
        if (hiphase) {
            ch_hiphase = ch_align.join(ch_raw_vcfs.groupTuple())
            HIPHASE(ch_hiphase, ch_fasta)
            ch_hbam = HIPHASE.out.align

            ch_all_vcfs = HIPHASE.out.vari.flatMap { meta, vcfs, tbis ->
                vcfs.collect { vcf ->
                    tuple(meta, vcf, tbis.find { tbi -> tbi.name == "${vcf.name}.tbi" })
                }
            }

            if (steller) {
                ch_te = channel.value(file(params.te, checkIfExists: true))
                STELLER(ch_hbam, ch_fasta, ch_te)
                ch_all_vcfs = ch_all_vcfs.mix(STELLER.out.vari)
            }
        } else {
            ch_all_vcfs = ch_raw_vcfs
        }

        if (paraphase) {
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

        if (qc) {
            ch_vcfs_qc = ch_all_vcfs.map { meta, vcf, _tbi -> tuple(meta, vcf) }
            QC(ch_read, ch_align, ch_vcfs_qc)
            ch_qc = QC.out.multiqcReport.mix(QC.out.multiqcData)
        }

    // PANGENOME WORKFLOW
    } else {
        // Stage graph indexes as inputs instead of passing host paths via ext.args.
        def gbz = requiredFile(params.ref, 'ref')
        def prefix = gbz.toString().replaceFirst(/\.gbz$/, '')
        def dist = file(params.dist ?: "${prefix}.dist", checkIfExists: true)
        def min = file(params.min ?: "${prefix}.longread.withzip.min", checkIfExists: true)
        def zipcodes = file(params.zipcodes ?: "${prefix}.longread.zipcodes", checkIfExists: true)
        ch_gbz = channel.value(tuple(gbz, dist, min, zipcodes))
        ch_pg = channel.value(requiredFile(params.pg, 'pg'))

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

    if (vep) {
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
