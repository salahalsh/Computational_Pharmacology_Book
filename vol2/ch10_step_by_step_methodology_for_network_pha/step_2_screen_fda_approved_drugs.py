# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 2: Drug Repurposing for COVID-19 > Step 2: Screen FDA-Approved Drugs
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def screen_approved_drugs(covid_targets_df):
    """
    Screen FDA-approved drugs for COVID-19 target overlap
    """
    # Simulate DrugBank query results
    # In practice, use DrugBank API or local database
    
    drug_targets = {
        'Baricitinib': {
            'Targets': ['JAK1', 'JAK2', 'STAT1', 'STAT2'],  # STAT overlap!
            'Approval': 'FDA (2018) - Rheumatoid arthritis',
            'Safety': 'Well-characterized',
            'BBW': False
        },
        'Camostat': {
            'Targets': ['TMPRSS2'],  # Direct hit!
            'Approval': 'Japan - Pancreatitis',
            'Safety': 'Good safety profile',
            'BBW': False
        },
        'Tocilizumab': {
            'Targets': ['IL6R', 'IL6'],  # IL-6 pathway!
            'Approval': 'FDA (2010) - RA, Cytokine release',
            'Safety': 'Well-known',
            'BBW': 'Yes - Infections'
        },
        'Apixaban': {
            'Targets': ['F10'],  # Coagulation!
            'Approval': 'FDA (2012) - Anticoagulant',
            'Safety': 'Excellent',
            'BBW': 'Yes - Bleeding risk'
        },
        'Losartan': {
            'Targets': ['AGTR1', 'ACE2'],  # ACE2 modulation!
            'Approval': 'FDA (1995) - Hypertension',
            'Safety': 'Excellent, long history',
            'BBW': False
        }
    }
    
    # Calculate target overlap
    repurposing_candidates = []
    covid_target_set = set(covid_targets_df['Target'])
    
    for drug, info in drug_targets.items():
        drug_target_set = set(info['Targets'])
        overlap = covid_target_set & drug_target_set
        
        repurposing_candidates.append({
            'Drug': drug,
            'Targets': ', '.join(info['Targets']),
            'COVID_Target_Overlap': len(overlap),
            'Overlapping_Targets': ', '.join(overlap) if overlap else 'None',
            'Approval_Status': info['Approval'],
            'Safety_Profile': info['Safety'],
            'Black_Box_Warning': 'Yes' if info['BBW'] else 'No',
            'Repurposing_Score': len(overlap) * 2 if not info['BBW'] else len(overlap)
        })
    
    candidates_df = pd.DataFrame(repurposing_candidates).sort_values('Repurposing_Score', ascending=False)
    
    print("✅ Drug Repurposing Screen Complete")
    print(f"\nTop Candidates:")
    print(candidates_df[['Drug', 'Overlapping_Targets', 'Repurposing_Score', 'Safety_Profile']].to_string(index=False))
    
    return candidates_df

candidates_df = screen_approved_drugs(covid_targets_df)
