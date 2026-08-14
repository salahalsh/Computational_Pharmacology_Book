// Source: Computational Pharmacology in Network Pharmacology (book)
// Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
// Section: 10.10.3 Workflow Management Systems > Nextflow Alternative
// Source file: chapter_10_section_10_reproducible_research.md
//
// Illustrative teaching code extracted from the book. Adapt file paths,
// package installs, and data inputs before running standalone.

#!/usr/bin/env nextflow

// Network Pharmacology Pipeline in Nextflow
// Author: Salah Alshehade

// Parameters
params.drug = "Berberine"
params.species = "human"
params.outdir = "results"

// Define channels
Channel
    .fromPath("data/raw/drugbank.xml")
    .set { drugbank_ch }

// Process: Extract drug targets
process extractTargets {
    publishDir "${params.outdir}/processed", mode: 'copy'
    
    input:
    path drugbank from drugbank_ch
    
    output:
    path "targets.csv" into targets_ch
    
    script:
    """
    python scripts/extract_targets.py \
        --drug ${params.drug} \
        --input ${drugbank} \
        --output targets.csv
    """
}

// Process: Build network
process buildNetwork {
    publishDir "${params.outdir}", mode: 'copy'
    
    input:
    path targets from targets_ch
    
    output:
    path "network.graphml" into network_ch
    path "network_stats.txt"
    
    script:
    """
    python scripts/build_network.py \
        --targets ${targets} \
        --species ${params.species} \
        --output network.graphml
    """
}

// Process: Pathway enrichment
process pathwayEnrichment {
    publishDir "${params.outdir}", mode: 'copy'
    
    input:
    path network from network_ch
    
    output:
    path "pathways.xlsx"
    
    script:
    """
    python scripts/enrichment.py \
        --network ${network} \
        --output pathways.xlsx
    """
}

workflow {
    extractTargets()
    buildNetwork()
    pathwayEnrichment()
}
