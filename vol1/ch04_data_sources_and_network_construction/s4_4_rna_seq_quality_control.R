# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 4: Data Sources and Network Construction
# Section: 4.4 Data Quality, Normalization, and Preprocessing > 4.4.1 Quality Control Principles > RNA-seq Quality Control
# Source file: section_4_4_data_preprocessing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

library(RSeQC)
library(Rsamtools)

# Read distribution (exon, intron, intergenic)
read_distribution.py -i sample.bam -r genes.bed > read_dist.txt

# Gene body coverage (5' to 3' bias)
geneBody_coverage.py -r genes.bed -i sample.bam -o output

# Check alignment rate
samtools flagstat sample.bam
# Target: ≥ 70% aligned, ≥ 60% uniquely aligned
