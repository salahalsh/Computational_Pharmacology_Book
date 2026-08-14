# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.7 Trajectory Analysis
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import numpy as np

def plot_rmsd(xvg_file, title='RMSD Analysis'):
    """
    Plot RMSD from GROMACS .xvg file
    
    Parameters:
    -----------
    xvg_file : str
        GROMACS .xvg output file
    title : str
        Plot title
    """
    # Read .xvg file (skip comments)
    time = []
    rmsd = []
    
    with open(xvg_file) as f:
        for line in f:
            if not line.startswith(('#', '@')):
                t, r = map(float, line.split())
                time.append(t)
                rmsd.append(r)
    
    time = np.array(time)
    rmsd = np.array(rmsd)
    
    # Plot
    fig, ax = plt.subplots(figsize=(10, 6))
    
    ax.plot(time, rmsd, linewidth=1.5, color='#4472C4')
    ax.axhline(rmsd.mean(), color='red', linestyle='--', 
               label=f'Mean: {rmsd.mean():.2f} nm')
    
    ax.set_xlabel('Time (ns)', fontsize=12, fontweight='bold')
    ax.set_ylabel('RMSD (nm)', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Remove top and right spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig(f'{xvg_file.replace(".xvg", ".png")}', dpi=300)
    
    print(f"✅ RMSD plot saved")
    print(f"   - Mean RMSD: {rmsd.mean():.3f} ± {rmsd.std():.3f} nm")
    print(f"   - Min: {rmsd.min():.3f} nm")
    print(f"   - Max: {rmsd.max():.3f} nm")
    
    return fig

# Plot
fig = plot_rmsd('rmsd_protein.xvg', 'Protein Backbone RMSD')
fig = plot_rmsd('rmsd_ligand.xvg', 'Ligand RMSD')

plt.show()
