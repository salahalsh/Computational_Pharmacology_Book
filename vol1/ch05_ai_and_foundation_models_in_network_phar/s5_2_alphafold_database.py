# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.1 AlphaFold2 and AlphaFold3: Architecture and Capabilities > AlphaFold Database
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import requests

def download_alphafold_structure(uniprot_id, output_dir="."):
    """Download pre-computed AlphaFold structure"""
    url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"
    response = requests.get(url)
    
    if response.status_code == 200:
        output_path = f"{output_dir}/AF-{uniprot_id}.pdb"
        with open(output_path, 'w') as f:
            f.write(response.text)
        print(f"Downloaded: {output_path}")
        return output_path
    else:
        print(f"Error: Structure not found for {uniprot_id}")
        return None

# Download human TP53 structure
tp53_structure = download_alphafold_structure("P04637")

# Download batch
uniprot_ids = ["P04637", "P53350", "Q00987"]  # TP53, PLK1, MDM2
structures = [download_alphafold_structure(uid) for uid in uniprot_ids]
