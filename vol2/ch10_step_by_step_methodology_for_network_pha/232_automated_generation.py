# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: License > 10.7.5 Step 23: Graphical Abstract and Visual Summary > 23.2 Automated Generation
# Source file: chapter_10_section_7_reporting_publication.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Circle

def create_graphical_abstract(journal='nature'):
    """
    Generate graphical abstract for network pharmacology
    """
    dimensions = {
        'nature': (4, 2),
        'science': (4, 2.25),
        'cell': (4, 3),
        'plos': (2, 4)
    }
    
    figsize = dimensions.get(journal, (4, 2))
    fig, ax = plt.subplots(figsize=figsize, facecolor='white')
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5)
    ax.axis('off')
    
    # Title
    ax.text(5, 4.7, 'Network Pharmacology Reveals Multi-Target Mechanism',
            ha='center', fontsize=10, fontweight='bold')
    
    # Compound
    compound = Circle((1.5, 3), 0.4, color='#4472C4', ec='black', lw=2)
    ax.add_patch(compound)
    ax.text(1.5, 3, 'Compound\nX', ha='center', va='center', 
            fontsize=8, color='white', fontweight='bold')
    
    # Network
    network_box = FancyBboxPatch((3.5, 2.4), 1.5, 1.2,
                                boxstyle="round,pad=0.05",
                                ec='#70AD47', fc='#E2F0D9', lw=2)
    ax.add_patch(network_box)
    ax.text(4.25, 3, 'Multi-Target\nNetwork', ha='center', fontsize=8)
    
    # Validation
    val_box = FancyBboxPatch((6.6, 2.4), 1.5, 1.2,
                            boxstyle="round,pad=0.05",
                            ec='#FFC000', fc='#FFF2CC', lw=2)
    ax.add_patch(val_box)
    ax.text(7.35, 3, 'Validation', ha='center', fontsize=8)
    
    # Outcome
    outcome_box = FancyBboxPatch((8.5, 2.4), 1.2, 1.2,
                                boxstyle="round,pad=0.05",
                                ec='#C00000', fc='#FFE6E6', lw=2)
    ax.add_patch(outcome_box)
    ax.text(9.1, 3, 'Therapeutic\nEffect', ha='center', 
            fontsize=8, fontweight='bold', color='#C00000')
    
    # Key findings
    ax.text(5, 1.2, 'Key Findings:', ha='center', fontsize=8, fontweight='bold')
    ax.text(5, 0.8, '• 15 hub targets • AMPK activation', ha='center', fontsize=7)
    ax.text(5, 0.4, '• 45% ↓ liver TG • Multi-target synergy', ha='center', fontsize=7)
    
    plt.tight_layout(pad=0.1)
    plt.savefig(f'graphical_abstract_{journal}.png', dpi=300, 
                bbox_inches='tight', facecolor='white')
    
    print(f"✅ Graphical Abstract: {journal}")
    return fig

# Generate for journals
for journal in ['nature', 'science', 'cell']:
    fig = create_graphical_abstract(journal)
    plt.close(fig)
