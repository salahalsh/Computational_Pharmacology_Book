# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 1: E-value for Unmeasured Confounding
# Source file: section_8_6_causal_inference_limitations.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

def calculate_evalue(observed_rr, ci_lower=None, ci_upper=None):
    """
    Calculate E-value for unmeasured confounding.
    
    E-value: minimum strength of confounder association (RR scale) 
    to explain away observed association.
    
    Parameters
    ----------
    observed_rr : float
        Observed risk ratio (or odds ratio if rare outcome)
    ci_lower : float, optional
        Lower bound of 95% CI (to calculate E-value for CI)
    
    Returns
    -------
    results : dict
        E-value for point estimate and CI
    """
    print("\n" + "="*70)
    print("E-VALUE FOR UNMEASURED CONFOUNDING")
    print("="*70)
    
    # E-value formula
    # Initialised, because the reporting below refers to it whether or not a
    # confidence limit was supplied. Without this, calculate_evalue(0.5,
    # ci_upper=0.8) raised UnboundLocalError.
    evalue_ci = None

    if observed_rr >= 1:
        evalue_point = observed_rr + np.sqrt(observed_rr * (observed_rr - 1))
    else:
        # For protective effects (RR < 1), use 1/RR
        rr_inv = 1 / observed_rr
        evalue_point = rr_inv + np.sqrt(rr_inv * (rr_inv - 1))
    
    print(f"\n📊 Observed Association:")
    print(f"  Risk Ratio: {observed_rr:.3f}")
    
    # E-value for the confidence limit nearest the null. For a positive
    # association that is the lower limit; for a protective one it is the
    # upper. Each branch therefore has to be reachable on its own argument,
    # which is why neither sits inside a guard on the other.
    if observed_rr >= 1:
        if ci_lower is not None:
            evalue_ci = (ci_lower + np.sqrt(ci_lower * (ci_lower - 1))
                         if ci_lower >= 1 else 1.0)   # 1.0 when the CI crosses the null
            print(f"  95% CI Lower Bound: {ci_lower:.3f}")
    else:
        if ci_upper is not None:
            if ci_upper < 1:
                ci_inv = 1 / ci_upper
                evalue_ci = ci_inv + np.sqrt(ci_inv * (ci_inv - 1))
            else:
                evalue_ci = 1.0
            print(f"  95% CI Upper Bound: {ci_upper:.3f}")
        elif ci_lower is not None:
            print("  (for a protective association the limit nearest the null is "
                  "the upper one; pass ci_upper for a confidence-bound E-value)")

    print(f"\n🎯 E-value Results:")
    print(f"  E-value (point): {evalue_point:.2f}")
    
    if evalue_ci is not None:
        print(f"  E-value (CI): {evalue_ci:.2f}")
    
    print(f"\n💡 Interpretation:")
    print(f"  An unmeasured confounder would need:")
    print(f"    - RR ≥ {evalue_point:.2f} with BOTH exposure AND outcome")
    print(f"    - To fully explain away the observed association")
    
    # No cut-off makes an E-value large or small. What matters is the
    # comparison with the confounders already measured and adjusted for: an
    # E-value of 5 is reassuring where the known risk factors carry risk ratios
    # near 2, and unremarkable where they carry risk ratios of 6. The earlier
    # version graded the same number "strong" above 3 and "moderate" above 2,
    # which invents a threshold the method does not have.
    print(f"\n  Judge this against the confounders you already adjusted for.")
    print(f"  It is reassuring only if their risk ratios fall well below "
          f"{evalue_point:.2f};")
    print(f"  if any measured confounder approaches it, an unmeasured one "
          f"plausibly could too.")
    if evalue_ci is not None:
        print(f"  The confidence-bound E-value of {evalue_ci:.2f} is the figure "
              f"a skeptical reader will weigh.")

    return {
        'observed_rr': observed_rr,
        'evalue_point': evalue_point,
        'evalue_ci': evalue_ci,
    }

# Example: E-value calculation
print("\n=== Example: E-value for Unmeasured Confounding ===")

# Scenario: Protein X associated with Disease Y
# A risk ratio of 2.5 from an observational study. The formula below is on the
# risk-ratio scale. An odds ratio may stand in for it when the outcome is rare;
# for a common outcome take the square root of the odds ratio first, and a
# hazard ratio needs its own conversion. The earlier version named this variable
# an odds ratio and then applied the risk-ratio formula to it unchanged.
observed_rr = 2.5
ci_lower = 1.8
ci_upper = 3.5

result = calculate_evalue(observed_rr, ci_lower=ci_lower, ci_upper=ci_upper)

# A protective association, to exercise the other branch. Here the confidence
# limit nearest the null is the upper one, so that is the limit the
# confidence-bound E-value must be computed from.
print("\n--- the same calculation for a protective association ---")
calculate_evalue(0.5, ci_lower=0.32, ci_upper=0.8)

# Visualize
fig, ax = plt.subplots(figsize=(10, 6))

# Confounding strength scenarios
# The curve rises steeply near the asymptote at RR_UD = RR_obs, and the pair
# the text quotes (3 with the outcome, 10 with the exposure) needs room, so
# the frame runs to 12 rather than 5, where that point fell outside the axes.
confounder_rr = np.linspace(1, 12, 400)
# Minimum RR with exposure needed to explain the observed RR away,
# given the confounder's RR with the outcome
# The boundary is where VanderWeele and Ding's bias factor equals the observed
# risk ratio: (RR_EU * RR_UD) / (RR_EU + RR_UD - 1) = RR_obs. Solving for the
# confounder-exposure association gives
#     RR_EU = RR_obs * (RR_UD - 1) / (RR_UD - RR_obs),
# a hyperbola with a vertical asymptote at RR_UD = RR_obs: no confounder whose
# association with the outcome is at or below RR_obs can explain the result away,
# however strong its association with the exposure. The earlier version plotted
# RR_obs / RR_UD, which has no asymptote, falls away to zero and so understates
# the confounding required at every point. The two curves meet only where
# RR_UD = RR_obs = 1.
with np.errstate(divide='ignore', invalid='ignore'):
    min_rr_exposure = np.where(
        confounder_rr > observed_rr,
        observed_rr * (confounder_rr - 1) / (confounder_rr - observed_rr),
        np.nan)

ax.fill_between(confounder_rr, min_rr_exposure, 12,
                where=np.isfinite(min_rr_exposure), 
               alpha=0.3, color='red', 
               label='Confounding strong enough to explain away association')

ax.plot([1, 12], [observed_rr, observed_rr], 'k--', linewidth=2, 
       label=f'Observed RR={observed_rr}')

# E-value point
ax.plot([result['evalue_point'], result['evalue_point']], [1, 12], 
       'r-', linewidth=3, label=f"E-value={result['evalue_point']:.2f}")

ax.set_xlabel('Confounder RR with Outcome', fontweight='bold', fontsize=12)
ax.set_ylabel('Confounder RR with Exposure', fontweight='bold', fontsize=12)
ax.set_title('E-value: Unmeasured Confounding Sensitivity', fontweight='bold', fontsize=14)
ax.legend()
ax.grid(alpha=0.3)
ax.set_xlim([1, 12])
ax.set_ylim([1, 12])

plt.tight_layout()
plt.show()
