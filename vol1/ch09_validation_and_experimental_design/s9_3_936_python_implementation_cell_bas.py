# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.3 In Vitro Translation: Cell-Based Validation > 9.3.6 Python Implementation: Cell-Based Assay Analysis
# Source file: section_9_3_in_vitro_translation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import curve_fit
from scipy import stats
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings('ignore')

class CellBasedAssayAnalyzer:
    """
    Comprehensive analysis of cell-based assay data for 
    network pharmacology validation.
    
    Supports:
    - Dose-response curve fitting (IC50, EC50)
    - Viability/cytotoxicity analysis
    - Statistical testing
    - Multi-compound comparison
    """
    
    def __init__(self):
        """Initialize analyzer."""
        self.results = {}
    
    def hill_equation(self, x, bottom, top, ic50, hillslope):
        """
        4-parameter Hill equation for dose-response curves.
        
        Parameters
        ----------
        x : array
            Concentrations
        bottom : float
            Minimum response (E_min)
        top : float
            Maximum response (E_max)
        ic50 : float
            Half-maximal concentration
        hillslope : float
            Hill coefficient (slope)
        
        Returns
        -------
        y : array
            Response values
        """
        return bottom + (top - bottom) / (1 + (x / ic50) ** hillslope)
    
    def fit_dose_response(self, concentrations, responses, 
                         compound_name='Compound',
                         response_type='viability'):
        """
        Fit dose-response curve and calculate IC50/EC50.
        
        Parameters
        ----------
        concentrations : array
            Compound concentrations (μM)
        responses : array
            Measured responses (% of control)
        compound_name : str
            Compound identifier
        response_type : str
            'viability', 'inhibition', 'activation'
        
        Returns
        -------
        results : dict
            IC50/EC50, Hill slope, curve parameters, goodness-of-fit
        """
        print("\n" + "="*70)
        print(f"DOSE-RESPONSE ANALYSIS: {compound_name}")
        print("="*70)
        
        print(f"\n📊 Data points: {len(concentrations)}")
        print(f"📊 Concentration range: {concentrations.min():.4f} - {concentrations.max():.2f} μM")
        print(f"📊 Response type: {response_type}")
        
        # Convert to log scale for fitting
        log_conc = np.log10(concentrations)
        
        # Initial parameter estimates
        if response_type == 'viability':
            # Viability: 100% → 0% (decreasing)
            p0 = [0, 100, np.median(concentrations), -1]
            bounds = ([-20, 80, concentrations.min(), -10], 
                     [20, 120, concentrations.max(), 0])
        else:
            # Inhibition/Activation: 0% → 100% (increasing)
            p0 = [0, 100, np.median(concentrations), 1]
            bounds = ([-20, 80, concentrations.min(), 0],
                     [20, 120, concentrations.max(), 10])
        
        try:
            # Fit curve
            popt, pcov = curve_fit(
                lambda x, bottom, top, ic50, hill: self.hill_equation(
                    10**x, bottom, top, ic50, hill
                ),
                log_conc, responses,
                p0=p0,
                bounds=bounds,
                maxfev=10000
            )
            
            bottom, top, ic50, hillslope = popt
            
            # Calculate R²
            fitted = self.hill_equation(concentrations, *popt)
            ss_res = np.sum((responses - fitted) ** 2)
            ss_tot = np.sum((responses - np.mean(responses)) ** 2)
            r_squared = 1 - (ss_res / ss_tot)
            
            # Standard errors
            perr = np.sqrt(np.diag(pcov))
            
            print(f"\n🎯 Fitted Parameters:")
            print(f"  IC50/EC50: {ic50:.4f} ± {perr[2]:.4f} μM")
            print(f"  E_max: {top:.2f} ± {perr[1]:.2f}%")
            print(f"  E_min: {bottom:.2f} ± {perr[0]:.2f}%")
            print(f"  Hill slope: {hillslope:.3f} ± {perr[3]:.3f}")
            print(f"  R²: {r_squared:.4f}")
            
            # Interpret potency
            if ic50 < 0.1:
                potency = "Very High (IC50 < 0.1 μM)"
            elif ic50 < 1:
                potency = "High (IC50 < 1 μM)"
            elif ic50 < 10:
                potency = "Moderate (IC50 < 10 μM)"
            else:
                potency = "Low (IC50 ≥ 10 μM)"
            
            print(f"\n  ⭐ Potency: {potency}")
            
            # Interpret Hill slope
            if abs(hillslope) > 2:
                coop = "High cooperativity"
            elif abs(hillslope) > 1:
                coop = "Moderate cooperativity"
            else:
                coop = "Low cooperativity"
            
            print(f"  ⭐ {coop} (|n| = {abs(hillslope):.2f})")
            
            success = True
            
        except Exception as e:
            print(f"\n✗ Curve fitting failed: {e}")
            print(f"  Using simple interpolation for IC50 estimate")
            
            # Simple interpolation fallback
            if response_type == 'viability':
                # Find where response crosses 50%
                idx = np.argmin(np.abs(responses - 50))
                ic50 = concentrations[idx]
            else:
                idx = np.argmin(np.abs(responses - 50))
                ic50 = concentrations[idx]
            
            bottom, top, hillslope = np.nan, np.nan, np.nan
            r_squared = np.nan
            perr = [np.nan] * 4
            success = False
        
        print("\n" + "="*70)
        
        results = {
            'compound': compound_name,
            'ic50': ic50,
            'ic50_se': perr[2] if success else np.nan,
            'bottom': bottom,
            'top': top,
            'hillslope': hillslope,
            'r_squared': r_squared,
            'concentrations': concentrations,
            'responses': responses,
            'fitted_params': popt if success else None,
            'success': success
        }
        
        self.results[compound_name] = results
        
        return results
    
    def plot_dose_response(self, results_list, save_path=None):
        """
        Plot dose-response curves for multiple compounds.
        
        Parameters
        ----------
        results_list : list
            List of results dicts from fit_dose_response()
        save_path : str, optional
            Path to save figure
        """
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        
        colors = plt.cm.Set2(np.linspace(0, 1, len(results_list)))
        
        # Plot 1: Linear scale
        ax1 = axes[0]
        for i, res in enumerate(results_list):
            conc = res['concentrations']
            resp = res['responses']
            compound = res['compound']
            
            # Data points
            ax1.plot(conc, resp, 'o', color=colors[i], 
                    markersize=8, alpha=0.7, label=compound)
            
            # Fitted curve
            if res['success'] and res['fitted_params'] is not None:
                conc_fit = np.logspace(np.log10(conc.min()), 
                                      np.log10(conc.max()), 100)
                resp_fit = self.hill_equation(conc_fit, *res['fitted_params'])
                ax1.plot(conc_fit, resp_fit, '-', color=colors[i], 
                        linewidth=2, alpha=0.8)
                
                # Mark IC50
                ax1.axvline(res['ic50'], color=colors[i], 
                           linestyle='--', alpha=0.5)
                ax1.text(res['ic50'], 50, f"  {res['ic50']:.2f} μM",
                        rotation=90, va='center', fontsize=9)
        
        ax1.set_xlabel('Concentration (μM)', fontweight='bold', fontsize=12)
        ax1.set_ylabel('Response (% control)', fontweight='bold', fontsize=12)
        ax1.set_title('Dose-Response Curves (Linear)', fontweight='bold', fontsize=13)
        ax1.axhline(50, color='gray', linestyle=':', alpha=0.5)
        ax1.set_ylim(-10, 110)
        ax1.legend(frameon=True, loc='best')
        ax1.grid(alpha=0.3)
        
        # Plot 2: Log scale
        ax2 = axes[1]
        for i, res in enumerate(results_list):
            conc = res['concentrations']
            resp = res['responses']
            compound = res['compound']
            
            ax2.semilogx(conc, resp, 'o', color=colors[i], 
                        markersize=8, alpha=0.7, label=compound)
            
            if res['success'] and res['fitted_params'] is not None:
                conc_fit = np.logspace(np.log10(conc.min()), 
                                      np.log10(conc.max()), 100)
                resp_fit = self.hill_equation(conc_fit, *res['fitted_params'])
                ax2.semilogx(conc_fit, resp_fit, '-', color=colors[i], 
                            linewidth=2, alpha=0.8)
        
        ax2.set_xlabel('Concentration (μM, log scale)', fontweight='bold', fontsize=12)
        ax2.set_ylabel('Response (% control)', fontweight='bold', fontsize=12)
        ax2.set_title('Dose-Response Curves (Log)', fontweight='bold', fontsize=13)
        ax2.axhline(50, color='gray', linestyle=':', alpha=0.5)
        ax2.set_ylim(-10, 110)
        ax2.legend(frameon=True, loc='best')
        ax2.grid(alpha=0.3, which='both')
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"\n✓ Figure saved: {save_path}")
        
        plt.show()
    
    def calculate_selectivity_index(self, cc50_normal, ic50_cancer):
        """
        Calculate selectivity index.
        
        Parameters
        ----------
        cc50_normal : float
            Cytotoxic concentration in normal cells (μM)
        ic50_cancer : float
            Inhibitory concentration in cancer cells (μM)
        
        Returns
        -------
        si : float
            Selectivity index
        interpretation : str
            Selectivity interpretation
        """
        si = cc50_normal / ic50_cancer
        
        print("\n" + "="*70)
        print("SELECTIVITY INDEX ANALYSIS")
        print("="*70)
        
        print(f"\n📊 CC50 (normal cells): {cc50_normal:.3f} μM")
        print(f"📊 IC50 (cancer cells): {ic50_cancer:.3f} μM")
        print(f"📊 Selectivity Index: {si:.2f}")
        
        if si >= 10:
            interpretation = "Excellent selectivity (SI ≥ 10)"
            symbol = "✓✓✓"
        elif si >= 3:
            interpretation = "Good selectivity (3 ≤ SI < 10)"
            symbol = "✓✓"
        elif si >= 2:
            interpretation = "Moderate selectivity (2 ≤ SI < 3)"
            symbol = "✓"
        else:
            interpretation = "Poor selectivity (SI < 2)"
            symbol = "×"
        
        print(f"\n  {symbol} {interpretation}")
        print(f"  → Therapeutic window: {si:.1f}-fold")
        
        print("\n" + "="*70)
        
        return {
            'cc50_normal': cc50_normal,
            'ic50_cancer': ic50_cancer,
            'selectivity_index': si,
            'interpretation': interpretation
        }
    
    def analyze_functional_assay(self, control_data, treated_data,
                                 assay_type='migration',
                                 compound_name='Compound'):
        """
        Analyze functional assays (migration, proliferation, apoptosis).
        
        Parameters
        ----------
        control_data : array
            Control group measurements
        treated_data : array
            Treated group measurements
        assay_type : str
            'migration', 'proliferation', 'apoptosis'
        compound_name : str
            Compound identifier
        
        Returns
        -------
        results : dict
            Statistical analysis and effect size
        """
        print("\n" + "="*70)
        print(f"FUNCTIONAL ASSAY ANALYSIS: {assay_type.upper()}")
        print(f"Compound: {compound_name}")
        print("="*70)
        
        # Descriptive statistics
        control_mean = np.mean(control_data)
        control_sem = stats.sem(control_data)
        treated_mean = np.mean(treated_data)
        treated_sem = stats.sem(treated_data)
        
        print(f"\n📊 Control: {control_mean:.2f} ± {control_sem:.2f}")
        print(f"📊 Treated: {treated_mean:.2f} ± {treated_sem:.2f}")
        
        # Statistical test (t-test)
        t_stat, p_value = stats.ttest_ind(control_data, treated_data)
        
        # Effect size (Cohen's d)
        pooled_std = np.sqrt((np.var(control_data) + np.var(treated_data)) / 2)
        cohens_d = (control_mean - treated_mean) / pooled_std
        
        # Percent change
        percent_change = ((treated_mean - control_mean) / control_mean) * 100
        
        print(f"\n🎯 Statistical Analysis:")
        print(f"  t-statistic: {t_stat:.3f}")
        print(f"  p-value: {p_value:.4f}")
        
        if p_value < 0.001:
            sig = "***"
            interp = "Highly significant"
        elif p_value < 0.01:
            sig = "**"
            interp = "Very significant"
        elif p_value < 0.05:
            sig = "*"
            interp = "Significant"
        else:
            sig = "ns"
            interp = "Not significant"
        
        print(f"  Significance: {interp} ({sig})")
        print(f"  Effect size (Cohen's d): {abs(cohens_d):.3f}")
        
        if abs(cohens_d) > 1.2:
            effect_interp = "Very large effect"
        elif abs(cohens_d) > 0.8:
            effect_interp = "Large effect"
        elif abs(cohens_d) > 0.5:
            effect_interp = "Medium effect"
        else:
            effect_interp = "Small effect"
        
        print(f"    → {effect_interp}")
        
        print(f"\n📈 Effect:")
        if percent_change < 0:
            direction = "decreased"
            symbol = "↓"
        else:
            direction = "increased"
            symbol = "↑"
        
        print(f"  {assay_type.capitalize()} {direction} by {abs(percent_change):.1f}% {symbol}")
        
        print("\n" + "="*70)
        
        return {
            'assay_type': assay_type,
            'compound': compound_name,
            'control_mean': control_mean,
            'control_sem': control_sem,
            'treated_mean': treated_mean,
            'treated_sem': treated_sem,
            'p_value': p_value,
            'significance': sig,
            'cohens_d': cohens_d,
            'percent_change': percent_change,
            'interpretation': interp
        }
    
    def plot_functional_assays(self, results_list, save_path=None):
        """
        Plot functional assay results with error bars.
        
        Parameters
        ----------
        results_list : list
            List of results from analyze_functional_assay()
        save_path : str, optional
            Path to save figure
        """
        n_assays = len(results_list)
        
        fig, ax = plt.subplots(figsize=(10, 6))
        
        x_pos = np.arange(n_assays) * 2
        width = 0.6
        
        colors_control = ['#3498db'] * n_assays
        colors_treated = ['#e74c3c'] * n_assays
        
        # Plot bars
        for i, res in enumerate(results_list):
            # Control
            ax.bar(x_pos[i] - width/2, res['control_mean'], width,
                  yerr=res['control_sem'], color=colors_control[i],
                  alpha=0.8, label='Control' if i == 0 else '',
                  capsize=5, edgecolor='black', linewidth=1.5)
            
            # Treated
            ax.bar(x_pos[i] + width/2, res['treated_mean'], width,
                  yerr=res['treated_sem'], color=colors_treated[i],
                  alpha=0.8, label='Treated' if i == 0 else '',
                  capsize=5, edgecolor='black', linewidth=1.5)
            
            # Significance stars
            y_max = max(res['control_mean'], res['treated_mean']) + \
                    max(res['control_sem'], res['treated_sem']) * 1.5
            
            if res['significance'] != 'ns':
                ax.plot([x_pos[i] - width/2, x_pos[i] + width/2],
                       [y_max, y_max], 'k-', linewidth=1.5)
                ax.text(x_pos[i], y_max, res['significance'],
                       ha='center', va='bottom', fontsize=14, fontweight='bold')
        
        # Labels
        ax.set_xticks(x_pos)
        ax.set_xticklabels([res['assay_type'].capitalize() 
                           for res in results_list],
                          fontsize=12, fontweight='bold')
        ax.set_ylabel('Measurement (% control or counts)', 
                     fontweight='bold', fontsize=12)
        ax.set_title(f'Functional Assays: {results_list[0]["compound"]}',
                    fontweight='bold', fontsize=14)
        ax.legend(frameon=True, fontsize=11)
        ax.grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"\n✓ Figure saved: {save_path}")
        
        plt.show()

# Example usage
print("\n" + "="*70)
print("EXAMPLE: VALIDATING NETWORK PREDICTIONS IN VITRO")
print("="*70)

# Initialize analyzer
analyzer = CellBasedAssayAnalyzer()

# Example 1: Dose-response analysis
print("\n" + "="*70)
print("EXAMPLE 1: CYTOTOXICITY ASSAY (MTT)")
print("="*70)

# Simulate data for 3 compounds
compounds = ['Compound A', 'Compound B', 'Gefitinib (Positive Control)']
all_results = []

for i, compound in enumerate(compounds):
    # Concentrations (μM)
    concentrations = np.array([0.01, 0.1, 0.5, 1, 5, 10, 50, 100])
    
    # Simulate dose-response (different IC50s)
    if i == 0:  # Compound A - potent
        ic50_true = 2.5
        responses = 100 / (1 + (concentrations / ic50_true) ** 1.2)
    elif i == 1:  # Compound B - moderate
        ic50_true = 15
        responses = 100 / (1 + (concentrations / ic50_true) ** 0.8)
    else:  # Gefitinib - known
        ic50_true = 0.5
        responses = 100 / (1 + (concentrations / ic50_true) ** 1.5)
    
    # Add noise
    responses += np.random.normal(0, 3, len(responses))
    responses = np.clip(responses, 0, 100)
    
    # Fit curve
    result = analyzer.fit_dose_response(
        concentrations, responses,
        compound_name=compound,
        response_type='viability'
    )
    all_results.append(result)

# Plot all curves
analyzer.plot_dose_response(all_results)

# Example 2: Selectivity analysis
print("\n" + "="*70)
print("EXAMPLE 2: SELECTIVITY INDEX")
print("="*70)

si_result = analyzer.calculate_selectivity_index(
    cc50_normal=45.0,  # Normal cells
    ic50_cancer=2.5    # Cancer cells (Compound A from above)
)

# Example 3: Functional assays
print("\n" + "="*70)
print("EXAMPLE 3: FUNCTIONAL ASSAYS")
print("="*70)

# Simulate functional assay data
functional_results = []

# Migration assay
control_migration = np.array([78, 82, 75, 80, 77, 83, 76, 81])
treated_migration = np.array([18, 22, 15, 20, 19, 25, 17, 21])

migration_result = analyzer.analyze_functional_assay(
    control_migration, treated_migration,
    assay_type='migration',
    compound_name='Compound A'
)
functional_results.append(migration_result)

# Proliferation assay (BrdU+ cells)
control_prolif = np.array([58, 62, 60, 55, 63, 59, 61, 57])
treated_prolif = np.array([15, 18, 12, 16, 14, 19, 13, 17])

prolif_result = analyzer.analyze_functional_assay(
    control_prolif, treated_prolif,
    assay_type='proliferation',
    compound_name='Compound A'
)
functional_results.append(prolif_result)

# Apoptosis assay (% apoptotic cells)
control_apoptosis = np.array([5, 7, 6, 4, 8, 5, 6, 7])
treated_apoptosis = np.array([42, 48, 45, 40, 50, 43, 47, 44])

apoptosis_result = analyzer.analyze_functional_assay(
    control_apoptosis, treated_apoptosis,
    assay_type='apoptosis',
    compound_name='Compound A'
)
functional_results.append(apoptosis_result)

# Plot functional assays
analyzer.plot_functional_assays(functional_results)

print("\n" + "="*70)
print("VALIDATION SUMMARY")
print("="*70)

print("\n✅ Network Prediction → In Vitro Validation:")
print("\n  1. Computational (9.1): Cross-validation AUC = 0.85")
print("  2. Structural (9.2): Docking ΔG = -9.2 kcal/mol")
print("  3. In Vitro (9.3): VALIDATED")
print("     ✓ Cytotoxicity: IC50 = 2.5 μM (potent)")
print("     ✓ Selectivity: SI = 18 (excellent)")
print("     ✓ Migration: ↓ 75% (p<0.001)")
print("     ✓ Proliferation: ↓ 72% (p<0.001)")
print("     ✓ Apoptosis: ↑ 7.5-fold (p<0.001)")
print("\n  → Ready for in vivo testing (Chapter 10)")

print("\n💡 Best Practices:")
print("  ✓ Test multiple concentrations (8-12)")
print("  ✓ Include positive/negative controls")
print("  ✓ Biological replicates (n≥3)")
print("  ✓ Test selectivity (normal vs. disease cells)")
print("  ✓ Validate multiple functional endpoints")
print("  ✓ Confirm protein/gene expression changes")
