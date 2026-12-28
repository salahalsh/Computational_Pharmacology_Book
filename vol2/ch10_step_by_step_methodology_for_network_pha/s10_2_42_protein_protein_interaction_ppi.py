# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.4 Step 4: Network Construction > 4.2 Protein-Protein Interaction (PPI) Network
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
Getting PPI data from STRING database
"""
import pandas as pd


# Method 1: Web interface
steps_web = [
    "1. Go to https://string-db.org/",
    "2. Select organism: Homo sapiens",
    "3. Input: List of genes (AMPK, Complex I, OCT1, etc.)",
    "4. Set confidence threshold: 0.4 (medium), 0.7 (high), 0.9 (highest)",
    "5. Download network: TSV format",
    "6. Import to Python/NetworkX"
]

# Method 2: Programmatic access (STRING API)
import requests

def get_string_interactions(gene_list, species=9606, score_threshold=400):
    """
    Get protein-protein interactions from STRING database
    
    Parameters:
    -----------
    gene_list : list
        List of gene symbols
    species : int
        NCBI taxonomy ID (9606 = Homo sapiens)
    score_threshold : int
        Minimum combined score (0-1000, recommend ≥400 for medium confidence)
        
    Returns:
    --------
    pandas.DataFrame : Interaction data
    """
    # STRING API endpoint
    url = "https://string-db.org/api/tsv/network"
    
    params = {
        'identifiers': '%0d'.join(gene_list),  # Gene list separated by newlines
        'species': species,
        'required_score': score_threshold
    }
    
    response = requests.get(url, params=params)
    
    if response.status_code == 200:
        # Parse TSV response
        lines = response.text.strip().split('\n')
        header = lines[0].split('\t')
        data = [line.split('\t') for line in lines[1:]]
        df = pd.DataFrame(data, columns=header)
        return df
    else:
        print(f"Error: {response.status_code}")
        return None

# Example usage:
target_genes = ['PRKAA1', 'NDUFS1', 'SLC22A1', 'HK2', 'INSR']  # Gene symbols for targets

ppi_data = get_string_interactions(target_genes, score_threshold=400)

if ppi_data is not None:
    print(f"Retrieved {len(ppi_data)} interactions")
    print(ppi_data.head())
