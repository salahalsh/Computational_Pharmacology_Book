# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.3 Workflow Management Systems > Nextflow Alternative
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Run workflow
nextflow run main.nf --drug Berberine --species human

# Resume from checkpoint
nextflow run main.nf -resume

# Generate execution report
nextflow run main.nf -with-report report.html
