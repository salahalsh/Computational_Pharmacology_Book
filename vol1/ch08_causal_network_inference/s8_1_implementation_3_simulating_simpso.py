# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 3: Simulating Simpson's Paradox
# Source file: section_8_1_correlation_vs_causation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def demonstrate_simpsons_paradox():
    """
    Demonstrate Simpson's Paradox with a drug efficacy example.
    """
    print("\n" + "="*70)
    print("SIMPSON'S PARADOX DEMONSTRATION")
    print("="*70)
    
    # Scenario: Two patient groups, two drugs
    
    # Group A: Healthy patients (easier to treat)
    # Drug X wins in BOTH subgroups, but is disproportionately allocated:
    # most Drug X patients are in the hard subgroup (B), most Drug Y in the easy one (A).
    drug_X_A_success = 18    # 90% success (few X patients here)
    drug_X_A_total = 20
    drug_Y_A_success = 144   # 80% success (most Y patients here)
    drug_Y_A_total = 180
    
    # Group B: Sick patients (harder to treat)
    drug_X_B_success = 72    # 40% success (most X patients here)
    drug_X_B_total = 180
    drug_Y_B_success = 6     # 30% success (few Y patients here)
    drug_Y_B_total = 20
    
    # Combined (ignoring groups)
    drug_X_total_success = drug_X_A_success + drug_X_B_success
    drug_X_total_patients = drug_X_A_total + drug_X_B_total
    drug_Y_total_success = drug_Y_A_success + drug_Y_B_success
    drug_Y_total_patients = drug_Y_A_total + drug_Y_B_total
    
    print(f"\n📊 Efficacy Results:\n")
    
    print(f"Group A (Healthy Patients):")
    print(f"  Drug X: {drug_X_A_success}/{drug_X_A_total} = {drug_X_A_success/drug_X_A_total*100:.1f}%")
    print(f"  Drug Y: {drug_Y_A_success}/{drug_Y_A_total} = {drug_Y_A_success/drug_Y_A_total*100:.1f}%")
    print(f"  → Drug X is BETTER\n")
    
    print(f"Group B (Sick Patients):")
    print(f"  Drug X: {drug_X_B_success}/{drug_X_B_total} = {drug_X_B_success/drug_X_B_total*100:.1f}%")
    print(f"  Drug Y: {drug_Y_B_success}/{drug_Y_B_total} = {drug_Y_B_success/drug_Y_B_total*100:.1f}%")
    print(f"  → Drug X is BETTER\n")
    
    print(f"Combined (Ignoring Groups):")
    print(f"  Drug X: {drug_X_total_success}/{drug_X_total_patients} = {drug_X_total_success/drug_X_total_patients*100:.1f}%")
    print(f"  Drug Y: {drug_Y_total_success}/{drug_Y_total_patients} = {drug_Y_total_success/drug_Y_total_patients*100:.1f}%")
    print(f"  → Drug Y appears BETTER! ⚠️ PARADOX\n")
    
    print(f"🔍 Explanation:")
    print(f"  • Most Drug X patients are in Group B (sick)")
    print(f"  • Most Drug Y patients are in Group A (healthy)")
    print(f"  • Patient health (confounder) creates paradox")
    print(f"  • ALWAYS stratify by confounders!")
    
    # Visualization
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    
    groups = ['Group A\n(Healthy)', 'Group B\n(Sick)', 'Combined']
    drug_X_rates = [
        drug_X_A_success/drug_X_A_total,
        drug_X_B_success/drug_X_B_total,
        drug_X_total_success/drug_X_total_patients
    ]
    drug_Y_rates = [
        drug_Y_A_success/drug_Y_A_total,
        drug_Y_B_success/drug_Y_B_total,
        drug_Y_total_success/drug_Y_total_patients
    ]
    
    x = np.arange(len(groups))
    width = 0.35
    
    for idx, (group, rate_X, rate_Y) in enumerate(zip(groups, drug_X_rates, drug_Y_rates)):
        ax = axes[idx]
        ax.bar([0], [rate_X], width=0.4, label='Drug X', color='steelblue', edgecolor='black')
        ax.bar([0.5], [rate_Y], width=0.4, label='Drug Y', color='indianred', edgecolor='black')
        ax.set_ylabel('Success Rate', fontweight='bold')
        ax.set_title(group, fontweight='bold', fontsize=14)
        ax.set_ylim(0, 1)
        ax.set_xticks([])
        ax.legend()
        ax.grid(axis='y', alpha=0.3)
        
        # Annotate which is better
        if rate_X > rate_Y:
            ax.text(0, rate_X + 0.05, f'{rate_X*100:.1f}%\n✓ Better', 
                   ha='center', fontweight='bold', color='green')
            ax.text(0.5, rate_Y + 0.05, f'{rate_Y*100:.1f}%', ha='center')
        else:
            ax.text(0, rate_X + 0.05, f'{rate_X*100:.1f}%', ha='center')
            ax.text(0.5, rate_Y + 0.05, f'{rate_Y*100:.1f}%\n✓ Better', 
                   ha='center', fontweight='bold', color='green')
        
        if idx == 2:  # Combined
            ax.text(0.25, 0.9, '⚠️ PARADOX!', ha='center', fontsize=12, 
                   fontweight='bold', color='red',
                   bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))
    
    plt.tight_layout()
    plt.show()
    
    print("\n" + "="*70)

# Demonstrate Simpson's Paradox
demonstrate_simpsons_paradox()
