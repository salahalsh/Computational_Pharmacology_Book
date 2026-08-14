# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > RNA-seq Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Run FastQC on raw FASTQ files
fastqc sample_R1.fastq.gz sample_R2.fastq.gz -o fastqc_output/

# Aggregate reports with MultiQC
multiqc fastqc_output/ -o multiqc_report/
