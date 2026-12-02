#!/usr/bin/env nextflow


nextflow.enable.dsl=2


params.samples = "${projectDir}/samples.tsv"

params.genome  = "GRCh38"
params.gtf     = "https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz"
params.index_dir = "s3://cnv-call-bucket-test/references/grch38_genome.tar.gz"
params.bin_dir = "${projectDir}/bin"


process PREPARE_HISAT2_INDEX {
    container "ubuntu:22.04"

    input:
    path index_tar

    output:
    path "hisat2_index", emit: index_dir

    script:
    """
    mkdir hisat2_index
    tar -xzf ${index_tar} -C hisat2_index --strip-components=1
    """
}

process DOWNLOAD_SRA {
    tag "$sample_id"

    container "quay.io/biocontainers/sra-tools:3.1.0--h9f5acd7_0"

    input:
    tuple val(sample_id), val(condition), val(sample_path)

    output:
    tuple val(sample_id), val(condition), path("${sample_id}_1.fastq.gz"), path("${sample_id}_2.fastq.gz")

    script:
    """
    prefetch ${sample_id} -p -v
    fasterq-dump --split-files --threads 4  --outdir . "${sample_id}"
    gzip -f "${sample_id}_1.fastq" "${sample_id}_2.fastq"

    """
}

process FASTQC {
    tag "$sample_id"

    container "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    publishDir "s3://cnv-call-bucket-test/results/fastqc", mode: 'copy'

    input:
    tuple val(sample_id), val(condition), path(read1), path(read2)

    output:
    tuple val(sample_id), val(condition), path(read1), path(read2)

    script:
    """
    fastqc -t 4 $read1 $read2
    """
}

process ALIGN_HISAT2 {
    tag "$sample_id"

    container "nanozoo/hisat2:2.2.1.commit7e01700--5e923e8"

    publishDir "s3://cnv-call-bucket-test/results/bam", mode: 'copy'

    input:
    tuple val(sample_id), val(condition), path(read1), path(read2)
    path index_dir

    output:
    tuple val(sample_id), val(condition), path("${sample_id}.bam"), emit: bam
    tuple val(sample_id), path("${sample_id}.bam.bai"), emit: bai

    script:
    """
    hisat2 \
        -p 4 \
        -x ${index_dir}/genome \
        -1 $read1 \
        -2 $read2 \
    | samtools sort -@ 4 -o ${sample_id}.bam -

    samtools index ${sample_id}.bam
    """
}

process DOWNLOAD_GTF {

    container 'ubuntu:22.04'

    output:
    path 'Homo_sapiens.GRCh38.112.gtf.gz', emit: gtf

    script:
    """
    apt-get update
    apt-get install -y wget
    wget -q \
      https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.gtf.gz \
      -O Homo_sapiens.GRCh38.112.gtf.gz
    """
}


process FEATURECOUNTS {
    tag "$sample_id"

    container "quay.io/biocontainers/subread:2.0.6--he4a0461_0"

    publishDir "s3://cnv-call-bucket-test/results/counts", mode: 'copy'

    input:
    tuple val(sample_id), val(condition), path(bam)
    path(gtf)

    output:
    tuple val(sample_id), val(condition), path("${sample_id}.counts.txt")

    script:
"""
    featureCounts \
        -T 4 \
        -p \
        --countReadPairs \
        -B \
        -a ${gtf} \
        -o ${sample_id}.counts.txt \
        ${bam}
    """
}



process MERGE_COUNTS {

    container "rocker/tidyverse:4.3.1"

    publishDir "s3://cnv-call-bucket-test/results/counts", mode: 'copy'

    input:
    path(count_files)
    path bin

    output:
    path "merged_counts.txt"

    script:
    """
   
    Rscript bin/merge_counts.R
    """
}

process DESEQ2_ANALYSIS {

    conda 'bioconda::bioconductor-deseq2 conda-forge::r-tidyverse'
    publishDir "s3://cnv-call-bucket-test/results/deseq2", mode: 'copy'

    input:
    path merged_counts
    path samples_file
    path bin

    script:
    """
    Rscript bin/deseq2_analysis.R \
        ${merged_counts} \
        ${samples_file}
    """
}

workflow {

    // Prepare HISAT2 index from S3 tarball
    index_ch = Channel.fromPath(params.index_dir)
    hisat2_index = PREPARE_HISAT2_INDEX(index_ch)

    samples_ch = Channel.fromPath(params.samples)

    reads = samples_ch
        .splitCsv(header:true, sep:'\t')
        .map { row ->
            tuple(
                row.sample,
                row.condition,
                row.path
            )
        }
    download_out = DOWNLOAD_SRA(reads)

    qc_out = FASTQC(download_out)

    bam_out = ALIGN_HISAT2(qc_out, hisat2_index.index_dir)

    gtf_ch = DOWNLOAD_GTF()

   counts_out = FEATURECOUNTS(bam_out.bam, gtf_ch.gtf)

    count_files_ch = counts_out
        .map { sample_id, condition, count_file -> count_file }
        .collect()

    bin_ch = Channel.fromPath(params.bin_dir)

    merged_out = MERGE_COUNTS(count_files_ch, bin_ch)

    deseq2_out = DESEQ2_ANALYSIS(merged_out,samples_ch, bin_ch)
}
