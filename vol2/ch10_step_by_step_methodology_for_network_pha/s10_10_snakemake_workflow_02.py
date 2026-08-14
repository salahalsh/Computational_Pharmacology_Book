# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.3 Workflow Management Systems > Snakemake Workflow
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# 1. Automatic dependency resolution
# If network.graphml is missing, Snakemake automatically runs:
# download_drugbank → process_drugbank → build_network

# 2. Parallel execution
snakemake --cores 8  # Use 8 CPU cores

# 3. Conditional re-execution
# Only re-runs if input files changed or output missing

# 4. Conda integration
# Each rule can have its own environment
rule analyze:
    conda: "envs/stats.yaml"  # Automatic env creation/activation

# 5. Resource management
rule memory_intensive:
    threads: 16
    resources:
        mem_mb=32000

# 6. Checkpoints (for dynamic workflows)
checkpoint determine_targets:
    output: "results/target_list.txt"
    # Output depends on input data

# 7. Logging
rule example:
    log: "logs/example.log"  # Automatic logging
