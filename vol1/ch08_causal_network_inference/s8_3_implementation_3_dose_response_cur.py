# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.3 Interventional Data Integration > 8.3.4 Python Implementation: Drug Perturbation Analysis > Implementation 3: Dose-Response Curve Fitting
# Source file: section_8_3_interventional_data_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit

def hill_equation(dose, bottom, top, ic50, hill_slope):
    """
    Four-parameter logistic (Hill) equation.
    
    Parameters
    ----------
    dose : array-like
        Drug concentrations
    bottom : float
        Minimum response
    top : float
        Maximum response
    ic50 : float
        Half-maximal inhibitory concentration
    hill_slope : float
        Steepness of curve
    
    Returns
    -------
    response : array-like
        Predicted response values
    """
    return bottom + (top - bottom) / (1 + 10**((np.log10(ic50) - np.log10(dose)) * hill_slope))

def fit_dose_response(doses, responses, drug_name='Drug'):
    """
    Fit dose-response curve and extract parameters.
    
    Parameters
    ----------
    doses : array-like
        Drug concentrations (M)
    responses : array-like
        Measured responses (0-100%)
    drug_name : str
        Name of drug for display
    
    Returns
    -------
    params : dict
        Fitted parameters (IC50, Hill slope, etc.)
    """
    print("\n" + "="*70)
    print(f"DOSE-RESPONSE CURVE FITTING: {drug_name}")
    print("="*70)
    
    # Initial parameter guesses
    bottom_guess = np.min(responses)
    top_guess = np.max(responses)
    ic50_guess = np.median(doses)
    hill_guess = 1.0
    
    # Bounds
    bounds = ([0, 0, doses.min()/100, 0.1],  # lower bounds
              [100, 150, doses.max()*100, 10])  # upper bounds
    
    # Fit curve
    try:
        params, covariance = curve_fit(
            hill_equation, doses, responses,
            p0=[bottom_guess, top_guess, ic50_guess, hill_guess],
            bounds=bounds,
            maxfev=10000
        )
        
        bottom, top, ic50, hill_slope = params
        
        # Calculate R²
        residuals = responses - hill_equation(doses, *params)
        ss_res = np.sum(residuals**2)
        ss_tot = np.sum((responses - np.mean(responses))**2)
        r_squared = 1 - (ss_res / ss_tot)
        
        # Calculate efficacy
        efficacy = top - bottom
        
        print(f"\n📊 Fitted Parameters:")
        print(f"  IC50: {ic50:.2e} M")
        print(f"  Hill Slope: {hill_slope:.2f}")
        print(f"  Bottom (min): {bottom:.1f}%")
        print(f"  Top (max): {top:.1f}%")
        print(f"  Efficacy: {efficacy:.1f}%")
        print(f"  R²: {r_squared:.3f}")
        
        print(f"\n💡 Interpretation:")
        if ic50 < 1e-6:
            print(f"  ✓ High potency (IC50 < 1 µM)")
        elif ic50 < 1e-5:
            print(f"  • Moderate potency (1 µM < IC50 < 10 µM)")
        else:
            print(f"  ⚠️  Low potency (IC50 > 10 µM)")
        
        if efficacy > 80:
            print(f"  ✓ High efficacy (max response > 80%)")
        elif efficacy > 50:
            print(f"  • Moderate efficacy (50% < max < 80%)")
        else:
            print(f"  ⚠️  Low efficacy (max response < 50%)")
        
        print("\n" + "="*70)
        
        return {
            'IC50': ic50,
            'Hill_Slope': hill_slope,
            'Bottom': bottom,
            'Top': top,
            'Efficacy': efficacy,
            'R_squared': r_squared,
            'Params': params
        }
        
    except Exception as e:
        print(f"\n❌ Curve fitting failed: {e}")
        return None

def visualize_dose_response(doses, responses, fit_params, drug_name='Drug'):
    """
    Visualize dose-response curve with fitted parameters.
    
    Parameters
    ----------
    doses : array-like
        Drug concentrations
    responses : array-like
        Measured responses
    fit_params : dict
        Fitted parameters from fit_dose_response
    drug_name : str
        Drug name
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Linear scale
    ax = axes[0]
    
    # Data points
    ax.scatter(doses, responses, s=100, c='blue', alpha=0.6, 
              edgecolors='black', linewidths=2, label='Data', zorder=3)
    
    # Fitted curve
    dose_range = np.logspace(np.log10(doses.min()), np.log10(doses.max()), 200)
    fitted = hill_equation(dose_range, *fit_params['Params'])
    ax.plot(dose_range, fitted, 'r-', linewidth=3, label='Fitted curve')
    
    # IC50 line
    ax.axvline(fit_params['IC50'], color='green', linestyle='--', 
              linewidth=2, label=f"IC50 = {fit_params['IC50']:.2e} M")
    ax.axhline(50, color='gray', linestyle=':', linewidth=1)
    
    ax.set_xscale('log')
    ax.set_xlabel('Drug Concentration (M)', fontweight='bold', fontsize=12)
    ax.set_ylabel('Response (%)', fontweight='bold', fontsize=12)
    ax.set_title(f'{drug_name} Dose-Response (Linear-Log)', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3)
    ax.set_ylim(-5, 105)
    
    # Log-log scale
    ax = axes[1]
    
    ax.scatter(doses, responses, s=100, c='blue', alpha=0.6, 
              edgecolors='black', linewidths=2, label='Data', zorder=3)
    ax.plot(dose_range, fitted, 'r-', linewidth=3, label='Fitted curve')
    
    ax.axvline(fit_params['IC50'], color='green', linestyle='--', 
              linewidth=2, label=f"IC50 = {fit_params['IC50']:.2e} M")
    
    ax.set_xscale('log')
    ax.set_xlabel('Drug Concentration (M)', fontweight='bold', fontsize=12)
    ax.set_ylabel('Response (%)', fontweight='bold', fontsize=12)
    ax.set_title(f'{drug_name} Dose-Response (Log-Linear)', fontweight='bold', fontsize=14)
    ax.legend()
    ax.grid(alpha=0.3, which='both')
    ax.set_ylim(-5, 105)
    
    plt.tight_layout()
    plt.show()

# Example: Dose-response curve
print("\n=== Example: Drug Dose-Response Analysis ===")

# Simulate dose-response data
np.random.seed(123)

# Doses: 10 nM to 100 µM
doses = np.logspace(-8, -4, 10)  # M

# True parameters
true_ic50 = 1e-6  # 1 µM
true_hill = 1.5
true_bottom = 5
true_top = 95

# Generate responses with noise
true_responses = hill_equation(doses, true_bottom, true_top, true_ic50, true_hill)
noisy_responses = true_responses + np.random.normal(0, 3, len(doses))

# Fit curve
fit_params = fit_dose_response(doses, noisy_responses, drug_name='Compound-X')

# Visualize
if fit_params:
    visualize_dose_response(doses, noisy_responses, fit_params, drug_name='Compound-X')
