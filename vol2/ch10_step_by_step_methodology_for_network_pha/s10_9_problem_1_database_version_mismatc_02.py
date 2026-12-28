# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 1: Database Version Mismatches
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def create_reproducible_network(species='human', db_version='fixed'):
    """
    Create network with version tracking for reproducibility
    """
    import datetime
    
    # Document database versions
    metadata = {
        'creation_date': str(datetime.date.today()),
        'STRING_version': '11.5',
        'DrugBank_version': '5.1.9',
        'DisGeNET_version': '7.0',
        'KEGG_release': '105.0',
        'species': species,
        'confidence_threshold': 0.7
    }
    
    # Store in network
    G = nx.Graph()
    G.graph['metadata'] = metadata
    
    # Add version to filename
    filename = f"network_{metadata['STRING_version']}_{metadata['creation_date']}.graphml"
    nx.write_graphml(G, filename)
    
    # Create metadata file
    import json
    with open(f"network_metadata_{metadata['creation_date']}.json", 'w') as f:
        json.dump(metadata, f, indent=2)
    
    print("✅ Reproducible Network Created")
    print(f"   Metadata saved to: network_metadata_{metadata['creation_date']}.json")
    
    return G, metadata

# Use
G, metadata = create_reproducible_network()
