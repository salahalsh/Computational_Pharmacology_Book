# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.3 Workflow Management Systems > Snakemake Workflow
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Dry run (see what will be executed)
snakemake -n

# Output:
# Job stats:
# job                      count
# ---------------------  -------
# all                          1
# build_network               1
# download_drugbank           1
# download_string             1
# pathway_enrichment          1
# plot_pathways               1
# process_drugbank            1
# visualize_network           1
# total                        8

# Run workflow (8 cores)
snakemake --cores 8 --use-conda

# Run with specific target
snakemake results/network.graphml --cores 4

# Create DAG visualization
snakemake --dag | dot -Tpdf > workflow.pdf

# Generate detailed report
snakemake --report report.html
