include { PBMM2        } from './modules/pbmm2.nf'
include { SAMTOOLS_FAI } from './modules/samtools_fai.nf'
include { TRGT         } from './modules/trgt.nf'
include { DEEPVARIANT  } from './modules/deepvariant.nf'
include { PBSV         } from './modules/pbsv.nf'
include { HIPHASE      } from './modules/hiphase.nf'
include { STELLER      } from './modules/steller.nf'
include { PARAPHASE    } from './modules/paraphase.nf'
include { QC1          } from './modules/qc1.nf'
include { QC2          } from './modules/qc2.nf'
include { QC3          } from './modules/qc3.nf'
include { MULTIQC      } from './modules/multiqc.nf'
include { CRAMINO      } from './modules/cramino.nf'
include { VEP          } from './modules/vep.nf'

workflow {

    main:

    ch_bam = Channel.fromPath(params.bam ?: "${params.datadir}/*.bam", checkIfExists: true)
        .map { bam ->
            def bai = file("${bam}.bai")

            def meta = [
                id: bam.baseName.replaceFirst(/\.targeted$/, ''),
                // '.targeted' -> PureTarget (true); '' -> WGS (false)
                targeted: bam.baseName.endsWith('.targeted'),
                aligned: bai.exists()
            ]

            tuple(meta, bam, bai)
        }
        .view()
        .branch { meta, bam, bai ->
            aligned: meta.aligned
                return tuple(meta, bam, bai)
            unaligned: true
                return tuple(meta, bam)
        }
    ch_fasta = Channel.value(file(params.fasta, checkIfExists: true))
    ch_bed = Channel.value(file(params.bed ?: "${params.datadir}/regions.bed", checkIfExists: true))
    ch_bed_trgt = Channel.value(file(params.bed_trgt ?: "${params.datadir}/repeats.bed", checkIfExists: true))
    ch_te = Channel.value(file(params.te, checkIfExists: true))

    //QC1: Samtools stats sobre ubams

    QC1(ch_bam.unaligned)

    // FASTA INDEX: Genera fai del fasta de referencia

    SAMTOOLS_FAI(ch_fasta)

    ch_ref = SAMTOOLS_FAI.out.ref

    // BAM ALIGNMENT

    PBMM2(ch_bam.unaligned, ch_fasta)

    ch_align = PBMM2.out.mix(ch_bam.aligned)

    // QC2: Analisis del alineamiento a con de Samtools y Mosdepth

    QC2(ch_align, ch_bed)

    // CALLERS: TRGT para repeats, Deepvariant para SNV (no funciona sin docker) y PBSV para SV

    TRGT(ch_align, ch_ref, ch_bed_trgt)

    //DEEPVARIANT(ch_align, ch_ref)

    PBSV(ch_align, ch_ref)

    // HIPHASE

    //Genera tuplas de la forma [meta, vcfs, idxs], donde vcfs = [trgt.vcf, pbsv.vcf] y idxs = [trgt.vcf.tbi, pbsv.vcf.tbi]
    ch_vcfs = TRGT.out.vari
        .mix(PBSV.out.vari)
        //.mix(DEEPVARIANT.out.vari)
        .groupTuple()

    //Añade bam y bai a cada tupla [meta, vcfs, idxs] según su meta
    ch_hiphase = ch_align
        .join(ch_vcfs)

    HIPHASE(ch_hiphase, ch_ref)

    // TE: Steller funciona mejor con bams faseados

    STELLER(HIPHASE.out.align, ch_ref, ch_te)

    // PARAPHASE

    PARAPHASE(ch_align, ch_ref)

    // QC3: Test con bcftools de todos los vcfs

    //Convierte [meta, vcfs, idx] en [meta, n0.vcf], [meta, n1.vcf]... para las salidas de HiPhase y Paraphase, y uno este con Steller
    ch_p_vcfs = HIPHASE.out.vari
        .flatMap { meta, vcfs, tbis ->
            (vcfs instanceof List ? vcfs : [vcfs])
                .collect { vcf -> tuple(meta, vcf) }
        }
        .mix(
            STELLER.out.vari,
            PARAPHASE.out.vari
                .flatMap { meta, vcfs ->
                    (vcfs instanceof List ? vcfs : [vcfs])
                        .collect { vcf -> tuple(meta, vcf) }
                }
        )

    //Une los tuples [meta, vcf] faseados con los no faseados
    ch_qc3 = ch_p_vcfs
        .mix(
            //Convierte [meta, vcfs, idx] en [meta, trgt.vcf], [meta, pbsv.vcf]
            ch_vcfs.flatMap { meta, vcfs, tbis ->
                (vcfs instanceof List ? vcfs : [vcfs])
                    .collect { vcf -> tuple(meta, vcf) }
            }
        )

    QC3(ch_qc3)

    // MULTIQC: Informe global de todos los QC

    //Genera un tuple con todos los txt sin meta
    ch_multiqc = QC2.out.txt
        .mix(QC3.out.txt)
        .map { meta, files -> files }
        .flatten()
        .collect()

    MULTIQC(ch_multiqc)

    //QCRAMINO: Cramino sobre bam y haplotagged bam

    //CRAMINO(ch_align.mix(HIPHASE.out.align))

    // VEP: Anota todos los vcfs faseados

    //VEP(ch_p_vcfs)

    // PUBLISH

    publish:

    fai = ch_ref.map { fasta, fai -> fai }
    alignment = ch_align

    //deepvariant = DEEPVARIANT.out.vari
    pbsv = PBSV.out.vari
    trgt = TRGT.out.vari
    trgtSpan = TRGT.out.span

    hiphase = HIPHASE.out.vari
    hiphaseBam = HIPHASE.out.align

    steller = STELLER.out.vari

    paraphase = PARAPHASE.out.vari
    paraphaseBam = PARAPHASE.out.align
    paraphaseJson = PARAPHASE.out.json

    multiqcReport = MULTIQC.out.report
    multiqcData = MULTIQC.out.data
    qc1 = QC1.out.txt
    qc2 = QC2.out.txt
    qc3 = QC3.out.txt
    //cramino = CRAMINO.out.json

    //vep = VEP.out.vari
}

output {
    fai {
        path ''
    }

    multiqcReport {
        path ''
    }

    multiqcData {
        path ''
    }

    qc1 {
        path { item -> "${item[0].id}/qc/1" }
    }

    qc2 {
        path { item -> "${item[0].id}/qc/2" }
    }

    qc3 {
        path { item -> "${item[0].id}/qc/3" }
    }

    //cramino {
    //    path { item -> "${item[0].id}/qc/cramino" }
    //}


    alignment {
        path { item -> "${item[0].id}/alignment" }
    }

    pbsv {
        path { item -> "${item[0].id}/variants/pbsv" }
    }

    //deepvariant {
    //    path { item -> "${item[0].id}/variants/deepvariant" }
    //}

    trgt {
        path { item -> "${item[0].id}/variants/trgt" }
    }

    trgtSpan {
        path { item -> "${item[0].id}/variants/trgt" }
    }

    steller {
        path { item -> "${item[0].id}/variants/steller" }
    }

    //vep {
    //    path { item -> "${item[0].id}/variants/vep" }
    //}

    hiphase {
        path { item -> "${item[0].id}/phasing/hiphase/vcfs" }
    }

    hiphaseBam {
        path { item -> "${item[0].id}/phasing/hiphase/bam" }
    }

    paraphase {
        path { item -> "${item[0].id}/phasing/paraphase/vcfs" }
    }

    paraphaseBam {
        path { item -> "${item[0].id}/phasing/paraphase/bam" }
    }

    paraphaseJson {
        path { item -> "${item[0].id}/phasing/paraphase" }
    }
}