# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.5 Batch Effects and Confounders > Problem: Batch Effects
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from combat.pycombat import pycombat

def correct_batch_effects(data, batch_labels):
    """
    Apply ComBat batch correction
    """
    print("Applying ComBat batch correction...")
    
    # data should be genes x samples
    data_corrected = pycombat(data, batch_labels)
    
    print("✅ Batch correction complete")
    print(f"   Input shape: {data.shape}")
    print(f"   Output shape: {data_corrected.shape}")
    
    return data_corrected

# Use
data_corrected = correct_batch_effects(expression_data, batch_ids)
