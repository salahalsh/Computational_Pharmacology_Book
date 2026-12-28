# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 2: Drug Repurposing for COVID-19 > Step 1: Define Target Space
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def get_covid19_targets():
    """
    Retrieve SARS-CoV-2 host interaction targets
    """
    # From Gordon et al., Nature 2020 + SARS-CoV-2 interactome
    covid_targets = {
        'Entry': ['ACE2', 'TMPRSS2', 'CTSL', 'FURIN'],
        'Replication': ['POLA1', 'PRIM1', 'PRIM2', 'RNASEH2A'],
        'Translation': ['EIF4E', 'EIF4G1', 'RPS3', 'RPS6'],
        'Immune_Evasion': ['IFNAR1', 'IFNAR2', 'STAT1', 'STAT2', 'IRF3', 'IRF7'],
        'Inflammation': ['IL6', 'IL1B', 'TNF', 'NFKB1', 'NLRP3'],
        'Coagulation': ['F2', 'F10', 'PLG', 'SERPINE1'],
        'Signaling': ['RIPK1', 'TBK1', 'AKT1', 'MAPK1', 'MAPK3']
    }
    
    # Flatten
    all_targets = []
    for category, targets in covid_targets.items():
        for target in targets:
            all_targets.append({
                'Target': target,
                'Category': category,
                'Druggable': target in ['ACE2', 'TMPRSS2', 'IL6', 'STAT1', 'NFKB1', 'AKT1', 'MAPK1']
            })
    
    targets_df = pd.DataFrame(all_targets)
    
    print("✅ COVID-19 Host Targets Retrieved")
    print(f"   - Total targets: {len(targets_df)}")
    print(f"   - Druggable targets: {targets_df['Druggable'].sum()}")
    print(f"\nTargets by category:")
    print(targets_df.groupby('Category').size())
    
    return targets_df

covid_targets_df = get_covid19_targets()
