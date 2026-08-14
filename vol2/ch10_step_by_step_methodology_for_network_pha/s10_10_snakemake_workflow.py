# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.3 Workflow Management Systems > Snakemake Workflow
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Snakefile for Network Pharmacology Analysis
# Author: Salah Alshehade

# Configuration
configfile: "config.yaml"

# Target rule (final outputs)
rule all:
    input:
        "results/network.graphml",
        "results/pathway_enrichment.xlsx",
        "figures/network_visualization.pdf",
        "figures/pathway_barplot.pdf"

# Download drug-target data from DrugBank
rule download_drugbank:
    output:
        "data/raw/drugbank.xml"
    params:
        version = config["databases"]["drugbank_version"]
    log:
        "logs/download_drugbank.log"
    conda:
        "envs/network.yaml"
    shell:
        """
        python scripts/download_drugbank.py \
            --version {params.version} \
            --output {output} \
            2> {log}
        """

# Download PPI data from STRING
rule download_string:
    output:
        "data/raw/string_ppi.txt"
    params:
        species = config["species"],
        score = config["string_confidence"]
    log:
        "logs/download_string.log"
    conda:
        "envs/network.yaml"
    shell:
        """
        python scripts/download_string.py \
            --species {params.species} \
            --score-threshold {params.score} \
            --output {output} \
            2> {log}
        """

# Process drug-target data
rule process_drugbank:
    input:
        "data/raw/drugbank.xml"
    output:
        "data/processed/berberine_targets.csv"
    params:
        drug = config["drug_name"]
    log:
        "logs/process_drugbank.log"
    conda:
        "envs/network.yaml"
    script:
        "scripts/extract_drug_targets.py"

# Build integrated network
rule build_network:
    input:
        targets = "data/processed/berberine_targets.csv",
        ppi = "data/raw/string_ppi.txt"
    output:
        network = "results/network.graphml",
        stats = "results/network_stats.txt"
    params:
        confidence = config["string_confidence"]
    log:
        "logs/build_network.log"
    conda:
        "envs/network.yaml"
    threads: 4
    script:
        "scripts/build_network.py"

# Pathway enrichment analysis
rule pathway_enrichment:
    input:
        network = "results/network.graphml"
    output:
        results = "results/pathway_enrichment.xlsx"
    params:
        organism = config["species"],
        fdr_threshold = config["enrichment_fdr"]
    log:
        "logs/pathway_enrichment.log"
    conda:
        "envs/stats.yaml"
    threads: 2
    script:
        "scripts/pathway_enrichment.py"

# Generate network visualization
rule visualize_network:
    input:
        network = "results/network.graphml"
    output:
        figure = "figures/network_visualization.pdf"
    log:
        "logs/visualize_network.log"
    conda:
        "envs/network.yaml"
    script:
        "scripts/visualize_network.py"

# Generate pathway barplot
rule plot_pathways:
    input:
        enrichment = "results/pathway_enrichment.xlsx"
    output:
        figure = "figures/pathway_barplot.pdf"
    params:
        top_n = config["plot_top_pathways"]
    log:
        "logs/plot_pathways.log"
    conda:
        "envs/stats.yaml"
    script:
        "scripts/plot_pathways.py"
