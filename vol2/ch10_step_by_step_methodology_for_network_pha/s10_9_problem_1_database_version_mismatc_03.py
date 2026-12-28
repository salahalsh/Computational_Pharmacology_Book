# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 1: Database Version Mismatches
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from datetime import datetime

import networkx as nx

def document_network_construction(G, output_file='network_construction_log.txt'):
    """
    Create detailed construction log
    """
    import sys
    import platform
    
    log = f"""
NETWORK CONSTRUCTION LOG
========================
Date: {datetime.datetime.now()}
Researcher: [Your Name]

SYSTEM INFORMATION
------------------
Python version: {sys.version}
Platform: {platform.platform()}
NetworkX version: {nx.__version__}

DATABASE VERSIONS
-----------------
STRING: v11.5 (downloaded 2024-01-15)
DrugBank: v5.1.9 (accessed 2024-01-15)
DisGeNET: v7.0 (downloaded 2024-01-10)
URL: https://www.disgenet.org/downloads

NETWORK PARAMETERS
------------------
Nodes: {G.number_of_nodes()}
Edges: {G.number_of_edges()}
Confidence threshold: {G.graph.get('confidence_threshold', 'N/A')}
Species: {G.graph.get('species', 'N/A')}

CONSTRUCTION STEPS
------------------
1. Downloaded STRING interactions (confidence > 0.7)
2. Filtered to high-confidence (> 900)
3. Added disease genes from DisGeNET (GDA score > 0.3)
4. Integrated drug-target from DrugBank

FILES GENERATED
---------------
- network_2024-01-15.graphml
- network_metadata_2024-01-15.json
- target_list.csv
- pathway_enrichment.xlsx
"""
    
    with open(output_file, 'w') as f:
        f.write(log)
    
    print(f"✅ Construction log saved: {output_file}")
    
    return log

log = document_network_construction(G)
