# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 5: Infer Cell-Cell Communication Networks (45 minutes) > Step 5.1: Load Ligand-Receptor Database
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def load_lr_database_tutorial():
    """
    Load ligand-receptor (L-R) pairs database.
    
    What are ligand-receptor pairs?
    - Ligand: Protein secreted by one cell (sender)
    - Receptor: Protein on another cell surface (receiver)
    - Binding = communication signal
    
    Example: IL6 (ligand) binds to IL6R (receptor)
    """
    print("\n" + "="*60)
    print("LIGAND-RECEPTOR DATABASE")
    print("="*60)
    
    print("\n📌 Loading L-R database...")
    
    # Simplified L-R database (real: use CellChat, CellPhoneDB, NicheNet)
    lr_pairs = {
        'VEGFA-FLT1': {'ligand': 'VEGFA', 'receptor': 'FLT1', 'pathway': 'VEGF', 'type': 'secreted'},
        'TGFB1-TGFBR1': {'ligand': 'TGFB1', 'receptor': 'TGFBR1', 'pathway': 'TGFβ', 'type': 'secreted'},
        'IL6-IL6R': {'ligand': 'IL6', 'receptor': 'IL6R', 'pathway': 'Cytokine', 'type': 'secreted'},
        'CXCL12-CXCR4': {'ligand': 'CXCL12', 'receptor': 'CXCR4', 'pathway': 'Chemokine', 'type': 'secreted'},
        'DLL1-NOTCH1': {'ligand': 'DLL1', 'receptor': 'NOTCH1', 'pathway': 'Notch', 'type': 'cell_contact'},
        'COL1A1-ITGA1': {'ligand': 'COL1A1', 'receptor': 'ITGA1', 'pathway': 'ECM', 'type': 'ECM_receptor'},
        'PDGFA-PDGFRA': {'ligand': 'PDGFA', 'receptor': 'PDGFRA', 'pathway': 'Growth', 'type': 'secreted'},
        'SPP1-CD44': {'ligand': 'SPP1', 'receptor': 'CD44', 'pathway': 'ECM', 'type': 'secreted'},
        'CD274-PDCD1': {'ligand': 'CD274', 'receptor': 'PDCD1', 'pathway': 'Immune_checkpoint', 'type': 'cell_contact'},
        'TNF-TNFRSF1A': {'ligand': 'TNF', 'receptor': 'TNFRSF1A', 'pathway': 'TNF', 'type': 'secreted'}
    }
    
    lr_df = pd.DataFrame(lr_pairs).T
    
    print(f"\n📊 L-R Database Summary:")
    print(f"  Total L-R pairs: {len(lr_df)}")
    print(f"\n  Interaction types:")
    for itype, count in lr_df['type'].value_counts().items():
        print(f"    • {itype}: {count} pairs")
    
    print(f"\n  Example L-R pairs:")
    for idx, (pair_name, row) in enumerate(lr_df.head(5).iterrows()):
        print(f"    {idx+1}. {row['ligand']} → {row['receptor']} ({row['pathway']})")
    
    print(f"\n  ⚠️  Real analysis: Use complete databases!")
    print(f"     • CellChat: ~2,000 pairs")
    print(f"     • CellPhoneDB: ~1,600 pairs")
    print(f"     • See Section 7.2 for details")
    
    print("\n" + "="*60)
    
    return lr_df

# Load L-R database
lr_database = load_lr_database_tutorial()
