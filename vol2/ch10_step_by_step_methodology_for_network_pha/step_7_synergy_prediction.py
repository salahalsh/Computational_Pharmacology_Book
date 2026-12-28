# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 7: Synergy Prediction
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def predict_tcm_synergy(G, shared_targets):
    """
    Predict synergistic effects based on shared targets
    """
    compounds = ['Berberine', 'Palmatine', 'Coptisine', 'Epiberberine']
    
    synergy_scores = []
    
    for i, comp1 in enumerate(compounds):
        for comp2 in compounds[i+1:]:
            # Get targets for each compound
            targets1 = set([n for n in G.neighbors(comp1) if G.nodes[n].get('node_type') != 'compound'])
            targets2 = set([n for n in G.neighbors(comp2) if G.nodes[n].get('node_type') != 'compound'])
            
            # Calculate overlap
            shared = targets1 & targets2
            unique1 = targets1 - targets2
            unique2 = targets2 - targets1
            
            # Synergy score: balance of shared and complementary targets
            if len(targets1) > 0 and len(targets2) > 0:
                overlap_score = len(shared) / min(len(targets1), len(targets2))
                complement_score = (len(unique1) + len(unique2)) / (len(targets1) + len(targets2))
                synergy_score = (overlap_score + complement_score) / 2
            else:
                synergy_score = 0
            
            synergy_scores.append({
                'Compound_A': comp1,
                'Compound_B': comp2,
                'Shared_Targets': len(shared),
                'Unique_A': len(unique1),
                'Unique_B': len(unique2),
                'Synergy_Score': synergy_score,
                'Shared_Target_Names': ', '.join(shared) if shared else 'None'
            })
    
    synergy_df = pd.DataFrame(synergy_scores).sort_values('Synergy_Score', ascending=False)
    
    print("✅ Synergy Prediction Complete")
    print("\nPredicted Compound Pairs for Synergy Testing:")
    print(synergy_df.head(3).to_string(index=False))
    
    return synergy_df

synergy_df = predict_tcm_synergy(G_tcm, shared_targets)
