# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.1 Cell-Cell Communication Networks > Ligand-Receptor Interaction Databases
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import cdist
from scipy.stats import pearsonr
import warnings
warnings.filterwarnings('ignore')

def load_lr_database(database='cellchatdb'):
    """
    Load ligand-receptor interaction database.
    
    Parameters
    ----------
    database : str
        Database name: 'cellchatdb', 'cellphonedb', 'custom'
    
    Returns
    -------
    lr_pairs : DataFrame
        L-R pairs with columns: ['ligand', 'receptor', 'interaction_name', 'pathway']
    """
    if database == 'cellchatdb':
        # Simulated CellChat-like database
        lr_pairs = pd.DataFrame({
            'interaction_name': [
                'TGFB1_TGFBR1', 'TGFB1_TGFBR2', 'VEGFA_FLT1', 'VEGFA_KDR',
                'IL6_IL6R', 'IL6_IL6ST', 'CXCL12_CXCR4', 'CCL5_CCR5',
                'PDGFB_PDGFRB', 'EGF_EGFR', 'FGF2_FGFR1', 'TNF_TNFRSF1A',
                'IFNG_IFNGR1', 'CD274_PDCD1', 'DLL1_NOTCH1', 'JAG1_NOTCH1',
                'WNT5A_FZD5', 'SEMA3A_NRP1', 'MIF_CD74', 'SPP1_CD44'
            ],
            'ligand': [
                'TGFB1', 'TGFB1', 'VEGFA', 'VEGFA', 
                'IL6', 'IL6', 'CXCL12', 'CCL5',
                'PDGFB', 'EGF', 'FGF2', 'TNF',
                'IFNG', 'CD274', 'DLL1', 'JAG1',
                'WNT5A', 'SEMA3A', 'MIF', 'SPP1'
            ],
            'receptor': [
                'TGFBR1', 'TGFBR2', 'FLT1', 'KDR',
                'IL6R', 'IL6ST', 'CXCR4', 'CCR5',
                'PDGFRB', 'EGFR', 'FGFR1', 'TNFRSF1A',
                'IFNGR1', 'PDCD1', 'NOTCH1', 'NOTCH1',
                'FZD5', 'NRP1', 'CD74', 'CD44'
            ],
            'pathway': [
                'TGFb', 'TGFb', 'VEGF', 'VEGF',
                'Cytokine', 'Cytokine', 'Chemokine', 'Chemokine',
                'Growth', 'Growth', 'Growth', 'Cytokine',
                'Cytokine', 'Immune_Checkpoint', 'Notch', 'Notch',
                'Wnt', 'Axon_Guidance', 'Cytokine', 'ECM'
            ],
            'interaction_type': [
                'Secreted', 'Secreted', 'Secreted', 'Secreted',
                'Secreted', 'Secreted', 'Secreted', 'Secreted',
                'Secreted', 'Secreted', 'Secreted', 'Secreted',
                'Secreted', 'Cell_Contact', 'Cell_Contact', 'Cell_Contact',
                'Secreted', 'Secreted', 'Secreted', 'ECM'
            ]
        })
    
    elif database == 'cellphonedb':
        # Simulated CellPhoneDB format
        lr_pairs = pd.DataFrame({
            'interaction_name': ['LIGAND1_RECEPTOR1', 'LIGAND2_RECEPTOR2'],
            'ligand': ['LIGAND1', 'LIGAND2'],
            'receptor': ['RECEPTOR1', 'RECEPTOR2'],
            'pathway': ['Pathway1', 'Pathway2'],
            'interaction_type': ['Secreted', 'Secreted']
        })
    
    else:
        raise ValueError(f"Unknown database: {database}")
    
    print(f"Loaded {len(lr_pairs)} ligand-receptor pairs from {database}")
    print(f"Pathways: {lr_pairs['pathway'].nunique()}")
    print(f"Interaction types: {lr_pairs['interaction_type'].value_counts().to_dict()}")
    
    return lr_pairs

# Load database
lr_db = load_lr_database('cellchatdb')
print("\n=== Example L-R Pairs ===")
print(lr_db.head(10))
