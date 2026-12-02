# RNA-seq-analysis

This repository contains a **Nextflow pipeline** to analyze RNA-Seq data from SRA samples.  
The pipeline performs the following steps:

1. Download SRA samples direclty, just write the SRA ID in the sample.tsv input file.
2. Perform quality control with FastQC (see the results here)
3. Align reads to the reference genome with HISAT2
4. Count reads per gene with featureCounts
5. Merge counts and perform differential expression analysis with DESeq2
6. Extract expression of FOXP3 and identify most differentially expressed genes

This runs in AWS batch with minimal cost, full  AWS run can be seen in the Sequera interface. Results for counts and plots can be found in this S3 bucket. 

Minimal cost by running on Spot intances instead on demand. The problem? The run might just die bc AWS claims the spot instence. New Nextflow versions try to reclaim spot instances automatically, and you can add this aws.batch.maxSpotAttempts = 3 to your config file so nextflow retries to get an EC2 at some point. Otherwise, it dies. No big deal, resume and keep going. 

---
If you dont know how to run AWS, or you dont even have