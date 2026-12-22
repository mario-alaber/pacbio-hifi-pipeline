#!/usr/bin/env bash
set -euo pipefail

MODE=${1:-}
case "$MODE" in
    linear|pangenome|both) ;;
    -h|--help|"")
        echo "Usage: bash download_data.sh {linear|pangenome|both} [data_dir]"
        echo "Options: THREADS=4 PREPARE_GRAPH=1 (set to 0 to skip graph indexes and PG)"
        [[ -n "$MODE" ]] && exit 0
        exit 1 ;;
    *) echo "Unknown mode: $MODE (use linear, pangenome or both)" >&2; exit 1 ;;
esac

ROOT=${2:-data}
WGS="$ROOT/wgs"
PAN="$ROOT/pangenome"
THREADS=${THREADS:-4}
PREPARE_GRAPH=${PREPARE_GRAPH:-1}

# Required tools (VG is only needed for graph preparation).
for tool in wget samtools gzip awk; do
    command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 1; }
done
if [[ "$MODE" != pangenome ]]; then
    for tool in bcftools bedtools; do
        command -v "$tool" >/dev/null || { echo "Missing tool: $tool" >&2; exit 1; }
    done
fi
if [[ "$MODE" != linear && "$PREPARE_GRAPH" == 1 ]]; then
    command -v vg >/dev/null || { echo "Missing vg; install VG or run with PREPARE_GRAPH=0" >&2; exit 1; }
fi

GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release
HG002="$GIAB/AshkenazimTrio/HG002_NA24385_son"
RELEASE="$HG002/v5.0q"
PACBIO=https://downloads.pacbcloud.com/public/revio/2024Q4/WGS/GIAB_trio/HG002_rep1
HPRC=https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/freeze1/minigraph-cactus/hprc-v1.1-mc-grch38
GRAPH=hprc-v1.1-mc-grch38.d9

mkdir -p "$WGS"/{pbsv,dv}
if [[ "$MODE" != pangenome ]]; then
    mkdir -p "$WGS"/{trgt,hiphase}
fi
if [[ "$MODE" != linear ]]; then
    mkdir -p "$PAN"
fi

# GRCh38 reference for PBMM2 and benchmarking
if [[ ! -s "$WGS/GRCh38.fasta" ]]; then
    wget -c "$GIAB/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz" \
        -O "$WGS/GRCh38.fasta.gz"
    gzip -dc "$WGS/GRCh38.fasta.gz" > "$WGS/GRCh38.fasta.tmp"
    mv "$WGS/GRCh38.fasta.tmp" "$WGS/GRCh38.fasta"
fi
samtools faidx "$WGS/GRCh38.fasta"
awk 'BEGIN{OFS="\t"} {print $1,0,$2}' "$WGS/GRCh38.fasta.fai" > "$WGS/regions.bed"

# PBSV and DeepVariant: GIAB v5.0q
for module in pbsv dv; do
    if [[ "$module" == pbsv ]]; then type=stvar; else type=smvar; fi
    prefix="HG002_GRCh38_v5.0q_${type}"
    for suffix in vcf.gz vcf.gz.tbi benchmark.bed; do
        wget -c "$RELEASE/$prefix.$suffix" -O "$WGS/$module/$prefix.$suffix"
    done
done

# Shared read source.
download_bam() {
    local bam="$1"
    if ! samtools quickcheck -u "$bam" 2>/dev/null; then
        wget -c "$PACBIO/m84039_241001_220042_s2.hifi_reads.bc2018.bam" -O "$bam"
    fi
    samtools quickcheck -u "$bam"
}

# Linear-specific inputs and benchmarks.
if [[ "$MODE" != pangenome ]]; then
    download_bam "$WGS/HG002.bam"

    # TRGT input catalog (whole genome, Adotto)
    if [[ ! -s "$WGS/trgt/repeats.bed" ]]; then
        wget -c 'https://zenodo.org/records/8329210/files/adotto_repeats.hg38.bed.gz' \
            -O "$WGS/trgt/repeats.bed.gz"
        gzip -dc "$WGS/trgt/repeats.bed.gz" > "$WGS/trgt/repeats.bed.tmp"
        mv "$WGS/trgt/repeats.bed.tmp" "$WGS/trgt/repeats.bed"
    fi

    # TRGT: reuse the v5.0q stvar VCF (contains small and large variants).
    # Its confidence BED is used provisionally, as in the chr20 pilot.
    prefix=HG002_GRCh38_v5.0q_stvar
    for suffix in vcf.gz vcf.gz.tbi benchmark.bed; do
        ln -sfn "../pbsv/$prefix.$suffix" "$WGS/trgt/$prefix.$suffix"
    done
    ln -sfn "$prefix.vcf.gz" "$WGS/trgt/truth.vcf.gz"
    ln -sfn "$prefix.vcf.gz.tbi" "$WGS/trgt/truth.vcf.gz.tbi"
    ln -sfn "$prefix.benchmark.bed" "$WGS/trgt/truth.benchmark.bed"

    # Select complete TRGT loci, including the VCF anchor base.
    # Exclude loci crossed by a truth variant, as in the chr20 pilot.
    awk 'BEGIN{OFS="\t"} $2>=1 {print $1,$2-1,$3}' \
        "$WGS/trgt/repeats.bed" > "$WGS/trgt/loci.bed.tmp"
    bedtools sort -i "$WGS/trgt/truth.benchmark.bed" | bedtools merge -i - \
        > "$WGS/trgt/confident.merged.bed.tmp"
    bedtools intersect -a "$WGS/trgt/loci.bed.tmp" \
        -b "$WGS/trgt/confident.merged.bed.tmp" -f 1 -u \
        > "$WGS/trgt/candidate.bed.tmp"
    bcftools query -f '%CHROM\t%POS0\t%END\n' "$WGS/trgt/truth.vcf.gz" \
        > "$WGS/trgt/variants.bed.tmp"
    bedtools intersect -a "$WGS/trgt/candidate.bed.tmp" \
        -b "$WGS/trgt/variants.bed.tmp" -wa -wb \
        | awk 'BEGIN{OFS="\t"} $5<$2 || $6>$3 {print $1,$2,$3}' \
        | sort -u > "$WGS/trgt/excluded.bed.tmp"
    awk 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1] {excluded[$1 FS $2 FS $3]=1;next} !(($1 FS $2 FS $3) in excluded)' \
        "$WGS/trgt/excluded.bed.tmp" "$WGS/trgt/candidate.bed.tmp" \
        > "$WGS/trgt/benchmark.trgt.bed.tmp"
    [[ -s "$WGS/trgt/benchmark.trgt.bed.tmp" ]] || { echo "No complete TRGT loci in the confidence BED" >&2; exit 1; }
    mv "$WGS/trgt/benchmark.trgt.bed.tmp" "$WGS/trgt/benchmark.trgt.bed"
    rm -- "$WGS/trgt/"{loci,confident.merged,candidate,variants,excluded}.bed.tmp

    # HiPhase: reuse the v5.0q small-variant truth and its own confidence BED.
    # Verify actual phase information before any switch-error evaluation.
    prefix=HG002_GRCh38_v5.0q_smvar
    bcftools query -f '[%GT\n]' "$WGS/dv/$prefix.vcf.gz" |
        awk -F'|' 'NF==2 && $1~/^[0-9]+$/ && $2~/^[0-9]+$/ && $1!=$2 {n++} END{print n+0}' \
        > "$WGS/hiphase/phased_het_count.txt"
    if [[ $(cat "$WGS/hiphase/phased_het_count.txt") == 0 ]]; then
        echo "WARNING: v5.0q small-variant VCF contains no phased diploid heterozygotes; phasing evaluation not ready." >&2
    fi
    for suffix in vcf.gz vcf.gz.tbi benchmark.bed; do
        ln -sfn "../dv/$prefix.$suffix" "$WGS/hiphase/$prefix.$suffix"
    done
    # Phase-block semantics (PS / chromosome-wide orientation) must be checked
    # before running WhatsHap compare. No evaluation is performed here.

fi

# Pangenome-specific inputs.
if [[ "$MODE" != linear ]]; then
    # HPRC v1.1 graph, GRCh38
    wget -c "$HPRC/$GRAPH.gbz" -O "$PAN/$GRAPH.gbz"

    # Convert the same HiFi reads to FASTQ for Giraffe.
    # Reuse a local WGS BAM if present; otherwise, in pangenome-only mode,
    # download to a temporary source file and remove it after conversion.
    if [[ ! -s "$PAN/HG002.fastq.gz" ]]; then
        SOURCE="$WGS/HG002.bam"
        TEMP_BAM=0
        if [[ "$MODE" == pangenome && ! -e "$SOURCE" ]]; then
            SOURCE="$PAN/HG002.source.bam"
            TEMP_BAM=1
        fi
        download_bam "$SOURCE"
        samtools fastq -@ "$THREADS" -n "$SOURCE" | gzip -c > "$PAN/HG002.fastq.gz.tmp"
        mv "$PAN/HG002.fastq.gz.tmp" "$PAN/HG002.fastq.gz"
        if [[ "$TEMP_BAM" == 1 ]]; then
            rm -- "$SOURCE"
        fi
    fi

    # Prepare inputs for GIRAFFE and AUGMENT (PACK and CALL use pipeline outputs).
    if [[ "$PREPARE_GRAPH" == 1 ]]; then
        PREFIX="$PAN/$GRAPH"

        # Long-read indexes; do not use the old short-read minimizer index.
        if [[ ! -s "$PREFIX.dist" || ! -s "$PREFIX.longread.withzip.min" || ! -s "$PREFIX.longread.zipcodes" ]]; then
            echo "Building Giraffe long-read indexes..."
            vg autoindex \
                --workflow lr-giraffe \
                --gbz "$PREFIX.gbz" \
                --prefix "$PREFIX" \
                -t "$THREADS"
        fi

        for suffix in dist longread.withzip.min longread.zipcodes; do
            [[ -s "$PREFIX.$suffix" ]] || { echo "Missing graph index: $PREFIX.$suffix" >&2; exit 1; }
        done

        # PackedGraph for augmentation; retain reference paths and graph topology,
        # omit compressed haplotype paths to limit memory use in the PG.
        if [[ ! -s "$PREFIX.pg" ]]; then
            echo "Converting GBZ to PackedGraph..."
            vg convert -p -H "$PREFIX.gbz" > "$PREFIX.pg.tmp"
            mv "$PREFIX.pg.tmp" "$PREFIX.pg"
        fi
    fi
fi

echo "Data preparation complete: $ROOT ($MODE)"
