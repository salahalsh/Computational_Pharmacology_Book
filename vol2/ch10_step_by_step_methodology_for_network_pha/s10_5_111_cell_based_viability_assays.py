# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.5 Experimental Validation > 10.5.1 Step 11: In Vitro Validation > 11.1 Cell-Based Viability Assays
# Source file: chapter_10_section_5_experimental_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def hill_equation(x, top, bottom, ic50, hill_slope):
    """
    Four-parameter Hill equation for dose-response curves
    
    Parameters:
    -----------
    x : array
        Concentrations
    top : float
        Maximum response (usually 100%)
    bottom : float
        Minimum response (usually 0%)
    ic50 : float
        Half-maximal inhibitory concentration
    hill_slope : float
        Hill slope (steepness)
        
    Returns:
    --------
    array : Predicted response
    """
    return bottom + (top - bottom) / (1 + (x / ic50) ** hill_slope)

def calculate_ic50(concentrations, viability):
    """
    Calculate IC₅₀ from dose-response data
    
    Parameters:
    -----------
    concentrations : array
        Compound concentrations (μM)
    viability : array
        % Cell viability (mean of replicates)
        
    Returns:
    --------
    dict : IC₅₀ and curve parameters
    """
    # Initial parameter guesses
    p0 = [
        100,  # top
        0,    # bottom
        np.median(concentrations),  # ic50
        1     # hill_slope
    ]
    
    # Fit curve
    try:
        params, covariance = curve_fit(
            hill_equation, 
            concentrations, 
            viability,
            p0=p0,
            maxfev=10000
        )
        
        top, bottom, ic50, hill_slope = params
        
        # Calculate R²
        residuals = viability - hill_equation(concentrations, *params)
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((viability - np.mean(viability))**2)
        r_squared = 1 - (ss_res / ss_tot)
        
        return {
            'IC50': ic50,
            'top': top,
            'bottom': bottom,
            'hill_slope': hill_slope,
            'r_squared': r_squared
        }
        
    except Exception as e:
        print(f"❌ Curve fitting failed: {e}")
        return None

def plot_dose_response(concentrations, viability, compound_name='Compound X'):
    """
    Create publication-quality dose-response curve
    
    Parameters:
    -----------
    concentrations : array
        Compound concentrations (μM)
    viability : array
        % Cell viability
    compound_name : str
        Name for plot title
    """
    # Calculate IC₅₀
    result = calculate_ic50(concentrations, viability)
    
    if result is None:
        return None
    
    # Generate smooth curve for plotting
    x_smooth = np.logspace(
        np.log10(concentrations.min()), 
        np.log10(concentrations.max()), 
        100
    )
    y_smooth = hill_equation(
        x_smooth, 
        result['top'], 
        result['bottom'], 
        result['IC50'], 
        result['hill_slope']
    )
    
    # Plot
    fig, ax = plt.subplots(figsize=(8, 6))
    
    # Data points
    ax.scatter(concentrations, viability, s=100, color='#4472C4', 
               alpha=0.7, edgecolors='black', linewidth=1, zorder=3,
               label='Experimental data')
    
    # Fitted curve
    ax.plot(x_smooth, y_smooth, '-', color='#C00000', linewidth=2,
            label=f'Fitted curve (R² = {result["r_squared"]:.3f})')
    
    # IC₅₀ line
    ax.axhline(50, color='gray', linestyle='--', linewidth=1, alpha=0.5)
    ax.axvline(result['IC50'], color='gray', linestyle='--', linewidth=1, alpha=0.5)
    
    # Formatting
    ax.set_xscale('log')
    ax.set_xlabel('Concentration (μM)', fontsize=12, fontweight='bold')
    ax.set_ylabel('Cell Viability (%)', fontsize=12, fontweight='bold')
    ax.set_title(f'{compound_name} Dose-Response Curve\nIC₅₀ = {result["IC50"]:.2f} μM', 
                 fontsize=14, fontweight='bold')
    ax.set_ylim(-5, 110)
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best')
    
    # Remove top and right spines
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    
    plt.tight_layout()
    plt.savefig(f'{compound_name}_dose_response.png', dpi=300, bbox_inches='tight')
    
    print(f"✅ Dose-Response Analysis Complete:")
    print(f"   - IC₅₀: {result['IC50']:.2f} μM")
    print(f"   - Hill Slope: {result['hill_slope']:.2f}")
    print(f"   - R²: {result['r_squared']:.3f}")
    
    return fig, result

# Example usage:
# Metformin in HepG2 cells (example data)
concentrations = np.array([0.1, 1, 10, 50, 100, 500, 1000])  # μM
viability = np.array([98, 95, 89, 67, 48, 22, 8])  # % of control

fig, result = plot_dose_response(concentrations, viability, 'Metformin')
plt.show()
