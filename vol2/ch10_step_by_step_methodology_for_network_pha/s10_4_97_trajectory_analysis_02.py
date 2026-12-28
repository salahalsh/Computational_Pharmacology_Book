# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.7 Trajectory Analysis
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def plot_rmsf(xvg_file, title='RMSF Analysis'):
    """
    Plot RMSF from GROMACS .xvg file
    """
    residue = []
    rmsf = []
    
    with open(xvg_file) as f:
        for line in f:
            if not line.startswith(('#', '@')):
                r, f_val = map(float, line.split())
                residue.append(int(r))
                rmsf.append(f_val)
    
    residue = np.array(residue)
    rmsf = np.array(rmsf)
    
    fig, ax = plt.subplots(figsize=(12, 6))
    
    ax.plot(residue, rmsf, linewidth=1.5, color='#ED7D31')
    ax.axhline(rmsf.mean(), color='red', linestyle='--',
               label=f'Mean: {rmsf.mean():.2f} nm')
    
    ax.set_xlabel('Residue Number', fontsize=12, fontweight='bold')
    ax.set_ylabel('RMSF (nm)', fontsize=12, fontweight='bold')
    ax.set_title(title, fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig(f'{xvg_file.replace(".xvg", ".png")}', dpi=300)
    
    print(f"✅ RMSF plot saved")
    print(f"   - Mean RMSF: {rmsf.mean():.3f} ± {rmsf.std():.3f} nm")
    print(f"   - Most flexible residue: {residue[rmsf.argmax()]} (RMSF={rmsf.max():.3f} nm)")
    
    return fig

fig = plot_rmsf('rmsf_protein.xvg', 'Per-Residue Fluctuation (RMSF)')
plt.show()
