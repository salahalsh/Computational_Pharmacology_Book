# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.4 In Vivo Validation: The Translation Challenge > 9.4.6 Python Implementation: In Vivo Study Design and Analysis
# Source file: section_9_4_in_vivo_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.integrate import trapz
import warnings
warnings.filterwarnings('ignore')

class InVivoStudyDesigner:
    """
    Tools for rigorous in vivo study design and analysis.
    
    Supports:
    - Power analysis and sample size calculation
    - Randomization and blinding
    - PK/PD analysis
    - Statistical analysis with multiple comparisons
    """
    
    def __init__(self):
        """Initialize study designer."""
        self.random_seed = 42
        np.random.seed(self.random_seed)
    
    def calculate_sample_size(self, effect_size, std_dev, alpha=0.05, 
                             power=0.80, test='two_sided'):
        """
        Calculate required sample size for desired statistical power.
        
        Parameters
        ----------
        effect_size : float
            Expected difference between groups (absolute units)
        std_dev : float
            Expected standard deviation (from pilot study)
        alpha : float
            Type I error rate (default: 0.05)
        power : float
            Desired statistical power (default: 0.80 = 80%)
        test : str
            'two_sided' or 'one_sided'
        
        Returns
        -------
        n : int
            Required sample size per group
        """
        print("\n" + "="*70)
        print("SAMPLE SIZE CALCULATION")
        print("="*70)
        
        print(f"\n📊 Input Parameters:")
        print(f"  Effect size (Δ): {effect_size}")
        print(f"  Standard deviation (σ): {std_dev}")
        print(f"  Alpha (α): {alpha}")
        print(f"  Power (1-β): {power}")
        print(f"  Test type: {test}")
        
        # Effect size (Cohen's d)
        cohens_d = effect_size / std_dev
        
        print(f"\n  Standardized effect size (Cohen's d): {cohens_d:.3f}")
        
        if cohens_d < 0.2:
            effect_interp = "Very small"
        elif cohens_d < 0.5:
            effect_interp = "Small"
        elif cohens_d < 0.8:
            effect_interp = "Medium"
        else:
            effect_interp = "Large"
        
        print(f"    → {effect_interp} effect")
        
        # Z-scores
        if test == 'two_sided':
            z_alpha = stats.norm.ppf(1 - alpha/2)
        else:
            z_alpha = stats.norm.ppf(1 - alpha)
        
        z_beta = stats.norm.ppf(power)
        
        # Sample size calculation
        n = 2 * ((z_alpha + z_beta) * std_dev / effect_size) ** 2
        n = int(np.ceil(n))
        
        # Add buffer for dropouts (10%)
        n_with_buffer = int(np.ceil(n * 1.1))
        
        print(f"\n🎯 Sample Size:")
        print(f"  Minimum required: n = {n} per group")
        print(f"  Recommended (with 10% dropout buffer): n = {n_with_buffer} per group")
        
        # Practical guidance
        if n < 5:
            print(f"\n  ⚠️  Very small sample size. Consider:")
            print(f"      - Effect size may be optimistic")
            print(f"      - Increase to n≥8 for robustness")
        elif n > 50:
            print(f"\n  ⚠️  Large sample size. Consider:")
            print(f"      - Effect size may be too small (clinically irrelevant?)")
            print(f"      - Reduce variability with better controls")
        else:
            print(f"\n  ✓ Sample size reasonable and achievable")
        
        print("\n" + "="*70)
        
        return {
            'n_per_group': n,
            'n_recommended': n_with_buffer,
            'cohens_d': cohens_d,
            'effect_interpretation': effect_interp,
            'total_animals': n_with_buffer * 2  # Two groups
        }
    
    def randomize_animals(self, animal_ids, groups, seed=None):
        """
        Randomize animals to experimental groups.
        
        Parameters
        ----------
        animal_ids : list
            List of animal identifiers (e.g., ['Mouse_1', 'Mouse_2', ...])
        groups : list
            List of group names (e.g., ['Control', 'Low', 'High'])
        seed : int, optional
            Random seed for reproducibility
        
        Returns
        -------
        assignment : dict
            {group_name: [animal_ids]}
        """
        print("\n" + "="*70)
        print("RANDOMIZATION")
        print("="*70)
        
        if seed is not None:
            np.random.seed(seed)
        
        n_animals = len(animal_ids)
        n_groups = len(groups)
        
        print(f"\n📊 Study Design:")
        print(f"  Total animals: {n_animals}")
        print(f"  Groups: {n_groups} ({', '.join(groups)})")
        print(f"  Animals per group: {n_animals // n_groups}")
        
        if n_animals % n_groups != 0:
            print(f"\n  ⚠️  Warning: Animal count not evenly divisible by group count")
            print(f"      Remainder: {n_animals % n_groups} animals")
        
        # Shuffle animals
        shuffled = animal_ids.copy()
        np.random.shuffle(shuffled)
        
        # Assign to groups
        animals_per_group = n_animals // n_groups
        assignment = {}
        
        print(f"\n🎲 Randomized Assignment:")
        
        for i, group in enumerate(groups):
            start_idx = i * animals_per_group
            
            if i == len(groups) - 1:
                # Last group gets any remainder
                end_idx = n_animals
            else:
                end_idx = (i + 1) * animals_per_group
            
            assignment[group] = shuffled[start_idx:end_idx]
            
            print(f"  {group}: {len(assignment[group])} animals")
            print(f"    {', '.join(assignment[group][:5])}" + 
                 (f", ..." if len(assignment[group]) > 5 else ""))
        
        print(f"\n  ✓ Randomization complete")
        print(f"  → Save assignment table for blinding")
        
        print("\n" + "="*70)
        
        return assignment
    
    def analyze_pk_parameters(self, time_points, concentrations, 
                             dose=None, route='PO'):
        """
        Analyze pharmacokinetic parameters from concentration-time data.
        
        Parameters
        ----------
        time_points : array
            Time points (hours)
        concentrations : array
            Drug concentrations (μM or ng/mL)
        dose : float, optional
            Administered dose (mg/kg)
        route : str
            Administration route ('PO', 'IV')
        
        Returns
        -------
        pk_params : dict
            PK parameters (C_max, T_max, AUC, T½, etc.)
        """
        print("\n" + "="*70)
        print("PHARMACOKINETIC ANALYSIS")
        print("="*70)
        
        print(f"\n📊 Data:")
        print(f"  Route: {route}")
        print(f"  Timepoints: {len(time_points)}")
        print(f"  Dose: {dose if dose else 'Not specified'} mg/kg")
        
        # C_max and T_max
        c_max = np.max(concentrations)
        t_max = time_points[np.argmax(concentrations)]
        
        # AUC (trapezoidal rule)
        auc = trapz(concentrations, time_points)
        
        # Half-life (terminal phase)
        # Use last 3-4 points for terminal slope
        terminal_points = 4
        if len(time_points) >= terminal_points:
            t_terminal = time_points[-terminal_points:]
            c_terminal = concentrations[-terminal_points:]
            
            # Log-linear regression
            log_c = np.log(c_terminal[c_terminal > 0])
            t_valid = t_terminal[c_terminal > 0]
            
            if len(log_c) >= 2:
                slope, intercept = np.polyfit(t_valid, log_c, 1)
                k_el = -slope  # Elimination rate constant
                t_half = np.log(2) / k_el
            else:
                t_half = np.nan
        else:
            t_half = np.nan
        
        print(f"\n🎯 PK Parameters:")
        print(f"  C_max: {c_max:.2f} μM")
        print(f"  T_max: {t_max:.2f} h")
        print(f"  AUC₀₋₂₄: {auc:.2f} μM·h")
        
        if not np.isnan(t_half):
            print(f"  T½: {t_half:.2f} h")
            
            # Dosing interval recommendation
            if t_half < 2:
                dosing_rec = "Q4-6H (short half-life, frequent dosing)"
            elif t_half < 6:
                dosing_rec = "Q8-12H (moderate half-life, twice daily)"
            elif t_half < 12:
                dosing_rec = "Q12-24H (longer half-life, once or twice daily)"
            else:
                dosing_rec = "Q24H or less frequent (long half-life)"
            
            print(f"  Dosing recommendation: {dosing_rec}")
        else:
            print(f"  T½: Could not calculate (insufficient terminal phase data)")
        
        # Therapeutic coverage assessment (if IC50 provided externally)
        print(f"\n💡 To assess therapeutic coverage:")
        print(f"     C_max / IC50 ratio:")
        print(f"       >10 = Excellent coverage")
        print(f"       3-10 = Good coverage")
        print(f"       1-3 = Marginal coverage")
        print(f"       <1 = Insufficient coverage")
        
        print("\n" + "="*70)
        
        return {
            'c_max': c_max,
            't_max': t_max,
            'auc': auc,
            't_half': t_half,
            'time_points': time_points,
            'concentrations': concentrations
        }
    
    def plot_pk_curve(self, pk_results, ic50=None, save_path=None):
        """
        Plot pharmacokinetic concentration-time curve.
        
        Parameters
        ----------
        pk_results : dict
            Results from analyze_pk_parameters()
        ic50 : float, optional
            In vitro IC50 for comparison
        save_path : str, optional
            Path to save figure
        """
        fig, ax = plt.subplots(figsize=(10, 6))
        
        time = pk_results['time_points']
        conc = pk_results['concentrations']
        
        # Plot concentration curve
        ax.plot(time, conc, 'o-', linewidth=2, markersize=8,
               color='#3498db', label='Plasma concentration')
        
        # Mark C_max
        ax.plot(pk_results['t_max'], pk_results['c_max'], 
               '*', markersize=20, color='#e74c3c',
               label=f"C_max = {pk_results['c_max']:.2f} μM")
        
        # IC50 reference line
        if ic50:
            ax.axhline(ic50, color='#2ecc71', linestyle='--', 
                      linewidth=2, label=f'IC50 = {ic50:.2f} μM')
            
            # Shade therapeutic window
            ax.fill_between(time, 0, ic50, alpha=0.2, color='gray',
                           label='Sub-therapeutic')
            ax.fill_between(time, ic50, max(conc)*1.2, alpha=0.2, 
                           color='green', label='Therapeutic range')
        
        ax.set_xlabel('Time (hours)', fontweight='bold', fontsize=12)
        ax.set_ylabel('Concentration (μM)', fontweight='bold', fontsize=12)
        ax.set_title('Pharmacokinetic Profile', fontweight='bold', fontsize=14)
        ax.legend(frameon=True, fontsize=10)
        ax.grid(alpha=0.3)
        ax.set_ylim(bottom=0)
        
        # AUC annotation
        auc_text = f"AUC = {pk_results['auc']:.1f} μM·h"
        ax.text(0.98, 0.02, auc_text, transform=ax.transAxes,
               ha='right', va='bottom', fontsize=11,
               bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
        
        plt.tight_layout()
        
        if save_path:
            plt.savefig(save_path, dpi=300, bbox_inches='tight')
            print(f"\n✓ Figure saved: {save_path}")
        
        plt.show()
    
    def analyze_in_vivo_efficacy(self, control_data, treatment_data,
                                 treatment_name='Treatment',
                                 endpoint='Outcome',
                                 multiple_comparison_correction='bonferroni'):
        """
        Analyze in vivo efficacy with proper statistical testing.
        
        Parameters
        ----------
        control_data : array
            Control group measurements
        treatment_data : array or dict
            Treatment group(s) measurements
            If dict: {group_name: measurements}
        treatment_name : str
            Treatment identifier
        endpoint : str
            Measured outcome
        multiple_comparison_correction : str
            'bonferroni', 'holm', or 'none'
        
        Returns
        -------
        results : dict
            Statistical analysis results
        """
        print("\n" + "="*70)
        print(f"IN VIVO EFFICACY ANALYSIS: {endpoint}")
        print("="*70)
        
        # Convert to dict if single treatment
        if not isinstance(treatment_data, dict):
            treatment_data = {treatment_name: treatment_data}
        
        n_comparisons = len(treatment_data)
        
        print(f"\n📊 Study Design:")
        print(f"  Control: n = {len(control_data)}")
        for group, data in treatment_data.items():
            print(f"  {group}: n = {len(data)}")
        print(f"  Total comparisons: {n_comparisons}")
        
        # Descriptive statistics
        control_mean = np.mean(control_data)
        control_sem = stats.sem(control_data)
        
        print(f"\n📈 Results:")
        print(f"  Control: {control_mean:.2f} ± {control_sem:.2f}")
        
        results = {}
        p_values = []
        
        for group, data in treatment_data.items():
            group_mean = np.mean(data)
            group_sem = stats.sem(data)
            
            # Statistical test (t-test)
            t_stat, p_value = stats.ttest_ind(control_data, data)
            p_values.append(p_value)
            
            # Effect size
            percent_change = ((group_mean - control_mean) / control_mean) * 100
            pooled_std = np.sqrt((np.var(control_data) + np.var(data)) / 2)
            cohens_d = abs(group_mean - control_mean) / pooled_std
            
            print(f"\n  {group}: {group_mean:.2f} ± {group_sem:.2f}")
            print(f"    Change: {percent_change:+.1f}%")
            print(f"    p-value: {p_value:.4f}")
            print(f"    Cohen's d: {cohens_d:.3f}")
            
            results[group] = {
                'mean': group_mean,
                'sem': group_sem,
                'p_value': p_value,
                'percent_change': percent_change,
                'cohens_d': cohens_d
            }
        
        # Multiple comparison correction
        if n_comparisons > 1 and multiple_comparison_correction != 'none':
            print(f"\n🔧 Multiple Comparison Correction ({multiple_comparison_correction}):")
            
            if multiple_comparison_correction == 'bonferroni':
                corrected_alpha = 0.05 / n_comparisons
                print(f"  Corrected α = 0.05 / {n_comparisons} = {corrected_alpha:.4f}")
            elif multiple_comparison_correction == 'holm':
                # Holm-Bonferroni
                sorted_p = np.sort(p_values)
                ranks = np.argsort(p_values) + 1
                corrected_alpha = 0.05 / (n_comparisons - ranks + 1)
            
            # Re-evaluate significance
            for i, (group, res) in enumerate(results.items()):
                if multiple_comparison_correction == 'bonferroni':
                    sig = res['p_value'] < corrected_alpha
                elif multiple_comparison_correction == 'holm':
                    sig = res['p_value'] < corrected_alpha[i]
                
                if sig:
                    results[group]['significance'] = "***" if res['p_value'] < 0.001 else \
                                                    "**" if res['p_value'] < 0.01 else "*"
                else:
                    results[group]['significance'] = "ns (after correction)"
                
                print(f"    {group}: {results[group]['significance']}")
        else:
            # No correction
            for group, res in results.items():
                if res['p_value'] < 0.001:
                    results[group]['significance'] = "***"
                elif res['p_value'] < 0.01:
                    results[group]['significance'] = "**"
                elif res['p_value'] < 0.05:
                    results[group]['significance'] = "*"
                else:
                    results[group]['significance'] = "ns"
        
        print("\n" + "="*70)
        
        return {
            'control': {'mean': control_mean, 'sem': control_sem},
            'treatments': results,
            'n_comparisons': n_comparisons
        }

# Example usage
print("\n" + "="*70)
print("EXAMPLE: IN VIVO STUDY DESIGN AND ANALYSIS")
print("="*70)

designer = InVivoStudyDesigner()

# Example 1: Power analysis
print("\n" + "="*70)
print("EXAMPLE 1: POWER ANALYSIS")
print("="*70)

sample_size_result = designer.calculate_sample_size(
    effect_size=25,  # Expected 25-unit reduction
    std_dev=15,      # From pilot study
    alpha=0.05,
    power=0.80
)

# Example 2: Randomization
print("\n" + "="*70)
print("EXAMPLE 2: RANDOMIZATION")
print("="*70)

animals = [f"Mouse_{i:02d}" for i in range(1, 31)]
groups = ['Control', 'Low Dose (10 mg/kg)', 'High Dose (30 mg/kg)']

assignment = designer.randomize_animals(animals, groups, seed=42)

# Example 3: PK analysis
print("\n" + "="*70)
print("EXAMPLE 3: PHARMACOKINETIC ANALYSIS")
print("="*70)

# Simulate PK data
time = np.array([0, 0.5, 1, 2, 4, 8, 12, 24])
# Concentration = C_max * exp(-k*t) + noise
k_abs = 2.0  # Absorption rate
k_el = 0.15  # Elimination rate
c_max_true = 8.0

conc = c_max_true * (k_abs/(k_abs-k_el)) * \
       (np.exp(-k_el*time) - np.exp(-k_abs*time))
conc += np.random.normal(0, 0.3, len(time))
conc = np.maximum(conc, 0)

pk_results = designer.analyze_pk_parameters(
    time, conc,
    dose=30,
    route='PO'
)

# Plot PK curve
designer.plot_pk_curve(pk_results, ic50=2.5)

# Example 4: Efficacy analysis
print("\n" + "="*70)
print("EXAMPLE 4: IN VIVO EFFICACY")
print("="*70)

# Simulate efficacy data (tumor volume)
control = np.array([850, 920, 780, 900, 870, 950, 830, 890, 860, 910])
low_dose = np.array([720, 680, 750, 700, 690, 730, 710, 740, 695, 720])
high_dose = np.array([420, 380, 450, 410, 400, 430, 440, 395, 415, 425])

efficacy_results = designer.analyze_in_vivo_efficacy(
    control,
    {'Low Dose (10 mg/kg)': low_dose, 'High Dose (30 mg/kg)': high_dose},
    endpoint='Tumor Volume (mm³)',
    multiple_comparison_correction='bonferroni'
)

print("\n💡 Interpretation:")
print("  ✓ Sample size adequate (n=10 per group)")
print("  ✓ Randomization ensures unbiased assignment")
print("  ✓ PK confirms therapeutic exposure (C_max = 3× IC50)")
print("  ✓ Efficacy demonstrated (high dose: -52%, p<0.001)")
print("  ✓ Network prediction VALIDATED in vivo")
