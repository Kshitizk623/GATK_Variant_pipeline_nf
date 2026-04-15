nextflow.enable.dsl = 2

params.samplesheet       = params.samplesheet ?: 'samplesheet.template.csv'
params.ref               = params.ref ?: null
params.dbsnp             = params.dbsnp ?: null
params.outdir            = params.outdir ?: 'results'
params.annotate          = params.annotate ?: false
params.funcotator_data   = params.funcotator_data ?: null
params.funcotator_refver = params.funcotator_refver ?: 'hg38'
params.fastqc            = params.fastqc ?: true

workflow {
    validateInputs()

    samples_ch = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row ->
            def sample_id = row.sample_id?.trim()
            def fastq_1   = file(row.fastq_1)
            def fastq_2   = file(row.fastq_2)
            tuple(sample_id, fastq_1, fastq_2)
        }

    ref_ch = Channel
        .fromPath(params.ref)
        .map { ref_fasta -> tuple(ref_fasta.baseName, ref_fasta) }
        | PREPARE_REFERENCE

    known_sites_ch = Channel
        .fromPath(params.dbsnp)
        .map { vcf -> tuple(vcf.baseName, vcf) }
        | PREPARE_KNOWN_SITES

    if ( params.fastqc ) {
        FASTQC(samples_ch)
    }

    align_input = samples_ch.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6], combined[7], combined[8], combined[9], combined[10], combined[11])
    }
    aligned_ch = ALIGN_BWA_MEM(align_input)

    dedup_ch = MARK_DUPLICATES(aligned_ch)

    dedup_ref_input = dedup_ch.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[5], combined[6], combined[7])
    }

    recal_input = dedup_ref_input.combine(known_sites_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[3], combined[4], combined[5], combined[7], combined[8])
    }

    recal_ch = BQSR_RECALIBRATE(recal_input)

    apply_input = dedup_ref_input.combine(recal_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[3], combined[4], combined[5], combined[7])
    }
    bqsr_ch = APPLY_BQSR(apply_input)

    metrics_input = bqsr_ch.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[4])
    }
    COLLECT_METRICS(metrics_input)

    haplo_input = bqsr_ch.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6])
    }
    HAPLOTYPE_CALLER(haplo_input)

    snp_filter_input = HAPLOTYPE_CALLER.out.raw_snps.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[3], combined[4], combined[5])
    }
    FILTER_SNPS(snp_filter_input)

    indel_filter_input = HAPLOTYPE_CALLER.out.raw_indels.combine(ref_ch).map { combined ->
        tuple(combined[0], combined[1], combined[3], combined[4], combined[5])
    }
    FILTER_INDELS(indel_filter_input)

    snp_pass = SELECT_PASS_SNPS(FILTER_SNPS.out.filtered_snps)
    indel_pass = SELECT_PASS_INDELS(FILTER_INDELS.out.filtered_indels)

    if ( params.annotate ) {
        if ( !params.funcotator_data ) {
            error "params.annotate was set, but params.funcotator_data is missing"
        }

        snp_annotate_input = snp_pass.combine(ref_ch).map { combined ->
            tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6])
        }
        annotated_snps = FUNCOTATOR_SNPS(snp_annotate_input)

        indel_annotate_input = indel_pass.combine(ref_ch).map { combined ->
            tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6])
        }
        annotated_indels = FUNCOTATOR_INDELS(indel_annotate_input)

        VARIANTS_TO_TABLE(annotated_snps)
    }
}

def validateInputs() {
    if ( !params.ref ) {
        error "Missing required parameter --ref"
    }
    if ( !params.dbsnp ) {
        error "Missing required parameter --dbsnp"
    }
    if ( !file(params.samplesheet).exists() ) {
        error "Samplesheet not found: ${params.samplesheet}"
    }
    if ( !file(params.ref).exists() ) {
        error "Reference fasta not found: ${params.ref}"
    }
    if ( !file(params.dbsnp).exists() ) {
        error "Known-sites VCF not found: ${params.dbsnp}"
    }
}

process FASTQC {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/fastqc", mode: 'copy'
    conda 'bioconda::fastqc=0.12.1'

    input:
    tuple val(sample_id), path(fastq_1), path(fastq_2)

    output:
    path("*_fastqc.html")
    path("*_fastqc.zip")

    script:
    """
    fastqc --outdir . ${fastq_1} ${fastq_2}
    """

    stub:
    """
    touch ${sample_id}_fastqc.html
    touch ${sample_id}_fastqc.zip
    """
}

process PREPARE_REFERENCE {
    tag "${ref_id}"
    label 'small'
    publishDir "${params.outdir}/reference", mode: 'copy'
    conda 'bioconda::samtools=1.20 bioconda::gatk4=4.5.0.0 bioconda::bwa=0.7.18'

    input:
    tuple val(ref_id), path(ref_fasta)

    output:
    tuple val(ref_id), path(ref_fasta), path("${ref_fasta.name}.fai"), path("${ref_id}.dict"), path("${ref_fasta.name}.amb"), path("${ref_fasta.name}.ann"), path("${ref_fasta.name}.bwt"), path("${ref_fasta.name}.pac"), path("${ref_fasta.name}.sa")

    script:
    """
    samtools faidx ${ref_fasta}
    gatk CreateSequenceDictionary -R ${ref_fasta} -O ${ref_id}.dict
    bwa index ${ref_fasta}
    """

    stub:
    """
    touch ${ref_fasta.name}.fai
    touch ${ref_id}.dict
    touch ${ref_fasta.name}.amb
    touch ${ref_fasta.name}.ann
    touch ${ref_fasta.name}.bwt
    touch ${ref_fasta.name}.pac
    touch ${ref_fasta.name}.sa
    """
}

process PREPARE_KNOWN_SITES {
    tag "${sites_id}"
    label 'small'
    publishDir "${params.outdir}/known_sites", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sites_id), path(dbsnp_vcf)

    output:
    tuple val(sites_id), path(dbsnp_vcf), path("${dbsnp_vcf}.idx")

    script:
    """
    gatk IndexFeatureFile -I ${dbsnp_vcf}
    """

    stub:
    """
    touch ${dbsnp_vcf}.idx
    """
}

process ALIGN_BWA_MEM {
    tag "${sample_id}"
    label 'medium'
    publishDir "${params.outdir}/aligned", mode: 'copy'
    conda 'bioconda::bwa=0.7.18 bioconda::samtools=1.20'

    input:
    tuple val(sample_id), path(fastq_1), path(fastq_2), path(ref_fasta), path(ref_fai), path(ref_dict), path(bwa_amb), path(bwa_ann), path(bwa_bwt), path(bwa_pac), path(bwa_sa)

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai")

    script:
    """
    bwa mem -t ${task.cpus} -R '@RG\\tID:${sample_id}\\tPL:ILLUMINA\\tSM:${sample_id}' ${ref_fasta} ${fastq_1} ${fastq_2} \
      | samtools sort -@ ${task.cpus} -m 256M -o ${sample_id}.sorted.bam
    samtools index ${sample_id}.sorted.bam
    """

    stub:
    """
    touch ${sample_id}.sorted.bam
    touch ${sample_id}.sorted.bam.bai
    """
}

process MARK_DUPLICATES {
    tag "${sample_id}"
    label 'medium'
    publishDir "${params.outdir}/dedup", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0 bioconda::samtools=1.20'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.dedup.bam"), path("${sample_id}.dedup.bam.bai"), path("${sample_id}.markdup.metrics.txt")

    script:
    """
    gatk MarkDuplicates \
      -I ${bam} \
      -O ${sample_id}.dedup.bam \
      -M ${sample_id}.markdup.metrics.txt \
      --CREATE_INDEX false \
      --VALIDATION_STRINGENCY SILENT

    samtools index ${sample_id}.dedup.bam
    """

    stub:
    """
    touch ${sample_id}.dedup.bam
    touch ${sample_id}.dedup.bam.bai
    touch ${sample_id}.markdup.metrics.txt
    """
}

process BQSR_RECALIBRATE {
    tag "${sample_id}"
    label 'medium'
    publishDir "${params.outdir}/bqsr", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(bam), path(bai), path(ref_fasta), path(ref_fai), path(ref_dict), path(known_sites_vcf), path(known_sites_index)

    output:
    tuple val(sample_id), path("${sample_id}.recal.table")

    script:
    """
    gatk BaseRecalibrator \
      -I ${bam} \
      -R ${ref_fasta} \
      --known-sites ${known_sites_vcf} \
      -O ${sample_id}.recal.table
    """

    stub:
    """
    touch ${sample_id}.recal.table
    """
}

process APPLY_BQSR {
    tag "${sample_id}"
    label 'medium'
    publishDir "${params.outdir}/bqsr", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0 bioconda::samtools=1.20'

    input:
    tuple val(sample_id), path(bam), path(bai), path(ref_fasta), path(ref_fai), path(ref_dict), path(recal_table)

    output:
    tuple val(sample_id), path("${sample_id}.bqsr.bam"), path("${sample_id}.bqsr.bam.bai")

    script:
    """
    gatk ApplyBQSR \
      -I ${bam} \
      -R ${ref_fasta} \
      --bqsr-recal-file ${recal_table} \
      -O ${sample_id}.bqsr.bam
    samtools index ${sample_id}.bqsr.bam
    """

    stub:
    """
    touch ${sample_id}.bqsr.bam
    touch ${sample_id}.bqsr.bam.bai
    """
}

process COLLECT_METRICS {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/metrics", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(bam), path(bai), path(ref_fasta)

    output:
    tuple val(sample_id), path("${sample_id}.alignment_metrics.txt"), path("${sample_id}.insert_size_metrics.txt"), path("${sample_id}.insert_size_histogram.pdf")

    script:
    """
    gatk --java-options "-Xmx1500m" CollectAlignmentSummaryMetrics \
      R=${ref_fasta} \
      I=${bam} \
      O=${sample_id}.alignment_metrics.txt

    gatk --java-options "-Xmx1500m" CollectInsertSizeMetrics \
      INPUT=${bam} \
      OUTPUT=${sample_id}.insert_size_metrics.txt \
      HISTOGRAM_FILE=${sample_id}.insert_size_histogram.pdf
    """

    stub:
    """
    touch ${sample_id}.alignment_metrics.txt
    touch ${sample_id}.insert_size_metrics.txt
    touch ${sample_id}.insert_size_histogram.pdf
    """
}

process HAPLOTYPE_CALLER {
    tag "${sample_id}"
    label 'large'
    publishDir "${params.outdir}/vcf", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(bam), path(bai), path(ref_fasta), path(ref_fai), path(ref_dict)

    output:
    tuple val(sample_id), path("${sample_id}.raw.vcf"), emit: raw_vcf
    tuple val(sample_id), path("${sample_id}.raw.snps.vcf"), emit: raw_snps
    tuple val(sample_id), path("${sample_id}.raw.indels.vcf"), emit: raw_indels

    script:
    """
    gatk HaplotypeCaller \
      -R ${ref_fasta} \
      -I ${bam} \
      -O ${sample_id}.raw.vcf

    gatk SelectVariants \
      -R ${ref_fasta} \
      -V ${sample_id}.raw.vcf \
      --select-type SNP \
      -O ${sample_id}.raw.snps.vcf

    gatk SelectVariants \
      -R ${ref_fasta} \
      -V ${sample_id}.raw.vcf \
      --select-type INDEL \
      -O ${sample_id}.raw.indels.vcf
    """

    stub:
    """
    touch ${sample_id}.raw.vcf
    touch ${sample_id}.raw.snps.vcf
    touch ${sample_id}.raw.indels.vcf
    """
}

process FILTER_SNPS {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/filtered", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(snps_vcf), path(ref_fasta), path(ref_fai), path(ref_dict)

    output:
    tuple val(sample_id), path("${sample_id}.filtered.snps.vcf"), emit: filtered_snps

    script:
    """
    gatk VariantFiltration \
      -R ${ref_fasta} \
      -V ${snps_vcf} \
      -O ${sample_id}.filtered.snps.vcf \
      -filter-name QD_filter -filter "QD < 2.0" \
      -filter-name FS_filter -filter "FS > 60.0" \
      -filter-name MQ_filter -filter "MQ < 40.0" \
      -filter-name SOR_filter -filter "SOR > 4.0" \
      -filter-name MQRankSum_filter -filter "MQRankSum < -12.5" \
      -filter-name ReadPosRankSum_filter -filter "ReadPosRankSum < -8.0" \
      -genotype-filter-expression "DP < 10" \
      -genotype-filter-name DP_filter \
      -genotype-filter-expression "GQ < 10" \
      -genotype-filter-name GQ_filter
    """

    stub:
    """
    touch ${sample_id}.filtered.snps.vcf
    """
}

process FILTER_INDELS {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/filtered", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(indels_vcf), path(ref_fasta), path(ref_fai), path(ref_dict)

    output:
    tuple val(sample_id), path("${sample_id}.filtered.indels.vcf"), emit: filtered_indels

    script:
    """
    gatk VariantFiltration \
      -R ${ref_fasta} \
      -V ${indels_vcf} \
      -O ${sample_id}.filtered.indels.vcf \
      -filter-name QD_filter -filter "QD < 2.0" \
      -filter-name FS_filter -filter "FS > 200.0" \
      -filter-name SOR_filter -filter "SOR > 10.0" \
      -genotype-filter-expression "DP < 10" \
      -genotype-filter-name DP_filter \
      -genotype-filter-expression "GQ < 10" \
      -genotype-filter-name GQ_filter
    """

    stub:
    """
    touch ${sample_id}.filtered.indels.vcf
    """
}

process SELECT_PASS_SNPS {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/analysis_ready", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0 bioconda::bcftools=1.20 bioconda::htslib=1.20'

    input:
    tuple val(sample_id), path(filtered_snps)

    output:
    tuple val(sample_id), path("${sample_id}.analysis-ready.snps.vcf.gz"), path("${sample_id}.analysis-ready.snps.vcf.gz.tbi")

    script:
    """
    gatk SelectVariants \
      -V ${filtered_snps} \
      --exclude-filtered \
      -O ${sample_id}.analysis-ready.snps.vcf

    bcftools view -i 'FMT/DP>=10 && FMT/GQ>=10' -Oz \
      -o ${sample_id}.analysis-ready.snps.vcf.gz \
      ${sample_id}.analysis-ready.snps.vcf
    tabix -p vcf ${sample_id}.analysis-ready.snps.vcf.gz
    """

    stub:
    """
    touch ${sample_id}.analysis-ready.snps.vcf.gz
    touch ${sample_id}.analysis-ready.snps.vcf.gz.tbi
    """
}

process SELECT_PASS_INDELS {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/analysis_ready", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0 bioconda::bcftools=1.20 bioconda::htslib=1.20'

    input:
    tuple val(sample_id), path(filtered_indels)

    output:
    tuple val(sample_id), path("${sample_id}.analysis-ready.indels.vcf.gz"), path("${sample_id}.analysis-ready.indels.vcf.gz.tbi")

    script:
    """
    gatk SelectVariants \
      -V ${filtered_indels} \
      --exclude-filtered \
      -O ${sample_id}.analysis-ready.indels.vcf

    bcftools view -i 'FMT/DP>=10 && FMT/GQ>=10' -Oz \
      -o ${sample_id}.analysis-ready.indels.vcf.gz \
      ${sample_id}.analysis-ready.indels.vcf
    tabix -p vcf ${sample_id}.analysis-ready.indels.vcf.gz
    """

    stub:
    """
    touch ${sample_id}.analysis-ready.indels.vcf.gz
    touch ${sample_id}.analysis-ready.indels.vcf.gz.tbi
    """
}

process FUNCOTATOR_SNPS {
    tag "${sample_id}"
    label 'large'
    publishDir "${params.outdir}/annotated", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(vcf_gz), path(vcf_tbi), path(ref_fasta), path(ref_fai), path(ref_dict)

    output:
    tuple val(sample_id), path("${sample_id}.funcotated.snps.vcf")

    script:
    """
    gatk Funcotator \
      --variant ${vcf_gz} \
      --reference ${ref_fasta} \
      --ref-version ${params.funcotator_refver} \
      --data-sources-path ${params.funcotator_data} \
      --output ${sample_id}.funcotated.snps.vcf \
      --output-file-format VCF
    """

    stub:
    """
    touch ${sample_id}.funcotated.snps.vcf
    """
}

process FUNCOTATOR_INDELS {
    tag "${sample_id}"
    label 'large'
    publishDir "${params.outdir}/annotated", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(vcf_gz), path(vcf_tbi), path(ref_fasta), path(ref_fai), path(ref_dict)

    output:
    tuple val(sample_id), path("${sample_id}.funcotated.indels.vcf")

    script:
    """
    gatk Funcotator \
      --variant ${vcf_gz} \
      --reference ${ref_fasta} \
      --ref-version ${params.funcotator_refver} \
      --data-sources-path ${params.funcotator_data} \
      --output ${sample_id}.funcotated.indels.vcf \
      --output-file-format VCF
    """

    stub:
    """
    touch ${sample_id}.funcotated.indels.vcf
    """
}

process VARIANTS_TO_TABLE {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/tables", mode: 'copy'
    conda 'bioconda::gatk4=4.5.0.0'

    input:
    tuple val(sample_id), path(annotated_vcf)

    output:
    tuple val(sample_id), path("${sample_id}.snps.table")

    script:
    """
    gatk VariantsToTable \
      -V ${annotated_vcf} \
      -F AC -F AN -F DP -F AF -F FUNCOTATION \
      -O ${sample_id}.snps.table
    """

    stub:
    """
    touch ${sample_id}.snps.table
    """
}
