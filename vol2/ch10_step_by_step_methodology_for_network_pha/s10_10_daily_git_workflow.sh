# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Daily Git Workflow
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Morning: Start work
git status                    # Check what changed
git pull                      # Get latest from collaborators

# Add new analysis script
cat > scripts/network_construction.py << 'EOF'
"""
Network Construction Pipeline
Author: Salah Alshehade
Date: 2024-02-13
"""

import networkx as nx
import pandas as pd

def build_drug_target_network(drug_targets, ppi_data):
    """
    Construct integrated drug-target-disease network
    
    Parameters
    ----------
    drug_targets : DataFrame
        Drug-target interactions from DrugBank
    ppi_data : DataFrame
        Protein-protein interactions from STRING
    
    Returns
    -------
    G : NetworkX Graph
        Integrated network
    """
    G = nx.Graph()
    
    # Add drug-target edges
    for _, row in drug_targets.iterrows():
        G.add_edge(row['drug'], row['target'], 
                   interaction='drug-target')
    
    # Add PPI edges
    for _, row in ppi_data.iterrows():
        if row['confidence'] > 0.7:
            G.add_edge(row['protein1'], row['protein2'],
                       interaction='PPI',
                       confidence=row['confidence'])
    
    return G

if __name__ == "__main__":
    # Load data
    drug_targets = pd.read_csv('data/processed/berberine_targets.csv')
    ppi_data = pd.read_csv('data/processed/string_ppi.csv')
    
    # Build network
    G = build_drug_target_network(drug_targets, ppi_data)
    
    # Save
    nx.write_graphml(G, 'results/network.graphml')
    print(f"Network created: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
EOF

# Stage the new file
git add scripts/network_construction.py

# Commit with descriptive message
git commit -m "Add network construction pipeline

- Integrate drug-target and PPI data
- Filter PPI by confidence >0.7
- Export as GraphML format
- Documented with docstrings"

# Continue working...
# Made changes to analysis
nano scripts/network_construction.py

# Check what changed
git diff scripts/network_construction.py

# Stage and commit changes
git add scripts/network_construction.py
git commit -m "Fix: Correct confidence score filtering

Changed from >0.7 to >=0.7 to include boundary value.
Affects 234 additional edges."

# End of day: Push to remote
git push origin main
