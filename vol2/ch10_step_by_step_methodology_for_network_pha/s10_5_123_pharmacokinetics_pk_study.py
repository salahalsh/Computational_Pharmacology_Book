# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.2 Step 12: In Vivo Validation > 12.3 Pharmacokinetics (PK) Study
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def analyze_pk_data(time, concentration):
    """
    Calculate basic PK parameters from concentration-time data
    
    Parameters:
    -----------
    time : array
        Time points (hours)
    concentration : array
        Plasma concentrations (ng/mL or μM)
        
    Returns:
    --------
    dict : PK parameters
    """
    from scipy import integrate
    
    # Cmax and Tmax
    cmax = np.max(concentration)
    tmax = time[np.argmax(concentration)]
    
    # AUC (trapezoidal method)
    auc = integrate.trapz(concentration, time)
    
    # Half-life (fit exponential decay to terminal phase)
    # Use last 4-5 points for terminal phase
    terminal_points = 5
    t_terminal = time[-terminal_points:]
    c_terminal = concentration[-terminal_points:]
    
    # Log-linear fit
    log_c = np.log(c_terminal)
    slope, intercept = np.polyfit(t_terminal, log_c, 1)
    
    # Half-life
    t_half = -np.log(2) / slope
    
    results = {
        'Cmax': cmax,
        'Tmax': tmax,
        'AUC_0-last': auc,
        't_half': t_half,
        'k_elimination': -slope
    }
    
    print(f"✅ PK Parameters:")
    print(f"   - Cmax: {cmax:.2f} ng/mL")
    print(f"   - Tmax: {tmax:.2f} h")
    print(f"   - AUC₀₋last: {auc:.2f} ng·h/mL")
    print(f"   - t₁/₂: {t_half:.2f} h")
    
    return results

def plot_pk_curve(time, concentration, compound_name='Compound'):
    """
    Plot concentration-time curve
    """
    fig, ax = plt.subplots(figsize=(8, 6))
    
    ax.plot(time, concentration, 'o-', color='#4472C4', 
            linewidth=2, markersize=8, markerfacecolor='white',
            markeredgewidth=2, markeredgecolor='#4472C4')
    
    # Log-scale y-axis (typical for PK)
    ax.set_yscale('log')
    
    ax.set_xlabel('Time (h)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Plasma Concentration (ng/mL)', fontsize=12, fontweight='bold')
    ax.set_title(f'{compound_name} Pharmacokinetics', fontsize=14, fontweight='bold')
    ax.grid(True, alpha=0.3)
    
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig(f'{compound_name}_PK_curve.png', dpi=300, bbox_inches='tight')
    
    return fig

# Example:
# time = np.array([0, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24])  # hours
# conc = np.array([0, 450, 890, 1200, 980, 520, 280, 150, 45, 8])  # ng/mL
# results = analyze_pk_data(time, conc)
# fig = plot_pk_curve(time, conc, 'Metformin')
