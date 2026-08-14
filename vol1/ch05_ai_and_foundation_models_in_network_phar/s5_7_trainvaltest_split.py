# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.1 Dataset Preparation > Train/Val/Test Split
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.model_selection import train_test_split

def create_splits(affinity_df, test_size=0.2, val_size=0.1, random_state=42):
    """
    Create train/val/test splits.
    
    Strategy: Random split (can also use cold-drug, cold-protein, or cold-pair splits)
    """
    # First split: train+val vs test
    train_val_df, test_df = train_test_split(
        affinity_df, 
        test_size=test_size, 
        random_state=random_state
    )
    
    # Second split: train vs val
    train_df, val_df = train_test_split(
        train_val_df,
        test_size=val_size / (1 - test_size),
        random_state=random_state
    )
    
    print(f"Train: {len(train_df)} pairs")
    print(f"Val: {len(val_df)} pairs")
    print(f"Test: {len(test_df)} pairs")
    
    return train_df, val_df, test_df

train_df, val_df, test_df = create_splits(affinity_df)
