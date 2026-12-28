# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 3: Multi-Target Drug Discovery for Alzheimer's Disease > Step 1: Multi-Target Docking Campaign
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def multi_target_docking_alzheimers():
    """
    Virtual screening against 5 AD-relevant targets
    """
    # Targets with PDB structures
    targets = {
        'AChE': {
            'PDB': '1EVE',
            'Function': 'Acetylcholinesterase - Cholinergic deficit',
            'Approved_Drugs': 'Donepezil, Rivastigmine'
        },
        'BChE': {
            'PDB': '1P0I',
            'Function': 'Butyrylcholinesterase - Cholinergic deficit',
            'Approved_Drugs': 'None'
        },
        'MAO-B': {
            'PDB': '2V5Z',
            'Function': 'Monoamine oxidase B - Dopamine degradation',
            'Approved_Drugs': 'Selegiline, Rasagiline'
        },
        'NMDAR': {
            'PDB': '4TLL',
            'Function': 'NMDA receptor - Glutamate excitotoxicity',
            'Approved_Drugs': 'Memantine'
        },
        'GSK3B': {
            'PDB': '1PYX',
            'Function': 'GSK-3β - Tau phosphorylation',
            'Approved_Drugs': 'None (development)'
        }
    }
    
    # Simulate docking results for compound library
    # In practice: AutoDock Vina for each target
    
    compound_hits = {
        'Compound_147': {
            'SMILES': 'COc1ccc2c(c1)nc(n2CCCCN3CCN(CC3)c4ccc(cc4)F)N',
            'AChE': -9.2, 'BChE': -8.8, 'MAO-B': -8.5, 'NMDAR': -7.1, 'GSK3B': -6.9
        },
        'Compound_283': {
            'SMILES': 'Cc1cc(C)nc(n1)N2CCN(CC2)C(=O)c3ccc(cc3)N4CCOCC4',
            'AChE': -8.9, 'BChE': -8.6, 'MAO-B': -9.1, 'NMDAR': -7.5, 'GSK3B': -7.8
        },
        'Compound_412': {
            'SMILES': 'COc1ccc(cc1OC)CCNc2ncnc3c2cc(cc3)Oc4ccccc4',
            'AChE': -9.5, 'BChE': -9.2, 'MAO-B': -8.9, 'NMDAR': -8.2, 'GSK3B': -8.4
        }
    }
    
    # Calculate multi-target score
    docking_results = []
    for compound, scores in compound_hits.items():
        smiles = scores.pop('SMILES')
        
        # Multi-target score: count targets with good binding (<-8.0)
        good_targets = sum(1 for s in scores.values() if s < -8.0)
        avg_score = sum(scores.values()) / len(scores)
        
        result = {
            'Compound': compound,
            'SMILES': smiles,
            **scores,
            'Avg_Score': avg_score,
            'Multi_Target_Count': good_targets,
            'Multi_Target_Score': good_targets * abs(avg_score)
        }
        docking_results.append(result)
    
    results_df = pd.DataFrame(docking_results).sort_values('Multi_Target_Score', ascending=False)
    
    print("✅ Multi-Target Docking Complete")
    print("\nTop Multi-Target Hits:")
    print(results_df[['Compound', 'AChE', 'BChE', 'MAO-B', 'Multi_Target_Count', 'Multi_Target_Score']].to_string(index=False))
    
    # Lead: Compound_412
    print("\n🎯 Lead Compound: Compound_412")
    print("   - Targets 5/5 proteins with strong affinity")
    print("   - Best balance of multi-target activity")
    print("   - Proceed to synthesis and validation")
    
    return results_df, 'Compound_412'

docking_df, lead_compound = multi_target_docking_alzheimers()
