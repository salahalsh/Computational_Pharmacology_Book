# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.3 Multi-Omics Integration in MAFLD Research > 12.3.5 Computational Multi-Omics Integration in Practice
# Source file: chapter_12_section_3_multi_omics_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

import statsmodels.api as sm

def mediation_analysis(df, exposure, mediator, outcome):
    """Baron-Kenny / product-of-coefficients mediation with proportion mediated.
    (In an MR setting, 'exposure' and 'mediator' are genetically instrumented.)"""
    # a: exposure -> mediator
    a = sm.OLS(df[mediator], sm.add_constant(df[exposure])).fit().params[exposure]
    # b and c': mediator + exposure -> outcome
    m = sm.OLS(df[outcome],
               sm.add_constant(df[[exposure, mediator]])).fit()
    b, c_prime = m.params[mediator], m.params[exposure]
    # c: total effect exposure -> outcome
    c = sm.OLS(df[outcome], sm.add_constant(df[exposure])).fit().params[exposure]
    indirect = a * b
    return {"total_effect": c, "direct_effect": c_prime,
            "indirect_effect": indirect,
            "proportion_mediated": indirect / c if c else np.nan}

# Simulate exposure (lymphocyte count) -> mediator (CD5) -> outcome (MAFLD risk)
rng = np.random.default_rng(11); n = 500
lymph = rng.normal(0,1,n)
cd5   = 0.6*lymph + rng.normal(0,1,n)
mafld = 0.15*lymph + 0.5*cd5 + rng.normal(0,1,n)     # ~mostly through CD5
df = pd.DataFrame({"lymphocyte":lymph, "CD5":cd5, "MAFLD":mafld})

med = mediation_analysis(df, "lymphocyte", "CD5", "MAFLD")
print("\nMediation (lymphocyte -> CD5 -> MAFLD):")
for k, v in med.items():
    print(f"  {k}: {v:.3f}")
