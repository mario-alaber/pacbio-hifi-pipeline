process STELLER {

    tag "${meta.id}"
    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai)
    path(te)

    output:
    tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi"), emit: vari

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.steller"

    """
    python ${projectDir}/tools/sTELLeR/steller/steller.py \\
        -b ${bam} \\
        -R ${fasta} \\
        -tf ${te} \\
        -o ${prefix} \\
        ${args}

    # Correct sTELLeR VCF formatting
    awk 'BEGIN{FS=OFS="\\t"}
        /^#/ {print; next}
        {
            gsub(/SVTPE=/,"SVTYPE=",\$8)
            n=split(\$8,info,";")
            for(i=1;i<=n;i++) {
                if(info[i] ~ /^MEINFO=/ && split(info[i],m,",")==3)
                    info[i]=info[i] ",."
            }
            \$8=info[1]
            for(i=2;i<=n;i++) \$8=\$8 ";" info[i]
            if(\$9!="TE:TS:HT:GT" || NF!=10) exit 1
            n=split(\$10,f,":")
            if(n==5) \$10=f[5] ":" f[1] "_" f[2] ":" f[3] ":" f[4]
            else if(n==4) \$10=f[4] ":" f[1] ":" f[2] ":" f[3]
            else exit 1
            \$9="GT:TE:TS:HT"
            print
        }
    ' ${prefix}_repeats.vcf > ${prefix}_repeats.tmp

    mv ${prefix}_repeats.tmp ${prefix}_repeats.vcf

    for vcf in *.vcf; do
        bcftools sort "\$vcf" -Oz -o "\$vcf.gz"
        bcftools index -t "\$vcf.gz"
    done
    """
}
