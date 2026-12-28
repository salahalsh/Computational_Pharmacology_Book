# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.5 Mendelian Randomization for Drug Target Validation > 8.5.7 Python Implementation: Colocalization Analysis
# Source file: section_8_5_mendelian_randomization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def bayesian_colocalization(beta_protein, beta_disease, se_protein, se_disease, 
                            p1=1e-4, p2=1e-4, p12=1e-5):
    """
    Simplified Bayesian colocalization analysis.
    
    Tests if protein and disease GWAS signals share same causal variant.
    
    Parameters
    ----------
    beta_protein, beta_disease : array-like
        Effect sizes for protein and disease at each SNP
    se_protein, se_disease : array-like
        Standard errors
    p1, p2 : float
        Prior probability that a SNP is associated with trait 1 or 2
    p12 : float
        Prior probability that a SNP is associated with BOTH traits
    
    Returns
    -------
    pp : dict
        Posterior probabilities for each hypothesis (H0-H4)
    """
    print("\n" + "="*70)
    print("BAYESIAN COLOCALIZATION ANALYSIS")
    print("="*70)
    
    # Convert to arrays
    beta_protein = np.array(beta_protein)
    beta_disease = np.array(beta_disease)
    se_protein = np.array(se_protein)
    se_disease = np.array(se_disease)
    
    n_snps = len(beta_protein)
    
    print(f"\n📊 Analysis Settings:")
    print(f"  Number of SNPs: {n_snps}")
    print(f"  Prior p1 (protein): {p1}")
    print(f"  Prior p2 (disease): {p2}")
    print(f"  Prior p12 (shared): {p12}")
    
    # Approximate Bayes Factors (ABF)
    # BF = sqrt(V / (V + SE²)) × exp(β²/(2×(V + SE²)) - β²/(2×SE²))
    # where V = prior variance (typically W² with W=0.2 for quantitative traits)
    
    W = 0.2  # Prior SD for effect size
    V = W**2
    
    # BF for protein
    z_protein = beta_protein / se_protein
    bf_protein = np.sqrt(V / (V + se_protein**2)) * \
                 np.exp(beta_protein**2 / (2 * (V + se_protein**2)) - 
                       beta_protein**2 / (2 * se_protein**2))
    
    # BF for disease
    z_disease = beta_disease / se_disease
    bf_disease = np.sqrt(V / (V + se_disease**2)) * \
                 np.exp(beta_disease**2 / (2 * (V + se_disease**2)) - 
                       beta_disease**2 / (2 * se_disease**2))
    
    # Posterior probabilities for each hypothesis (sum over SNPs)
    # H0: No association
    lbf_h0 = np.log(1 - p1) + np.log(1 - p2)
    
    # H1: Association with protein only
    lbf_h1 = np.log(p1) + np.log(bf_protein) + np.log(1 - p2)
    
    # H2: Association with disease only
    lbf_h2 = np.log(1 - p1) + np.log(p2) + np.log(bf_disease)
    
    # H3: Association with both, different variants
    lbf_h3 = np.log(p1) + np.log(bf_protein) + np.log(p2) + np.log(bf_disease) - np.log(p12)
    
    # H4: Association with both, SAME variant
    lbf_h4 = np.log(p12) + np.log(bf_protein * bf_disease)
    
    # Stack and compute posterior
    lbf_all = np.vstack([np.full(n_snps, lbf_h0), lbf_h1, lbf_h2, lbf_h3, lbf_h4])
    
    # Sum over SNPs (log-sum-exp for numerical stability)
    lbf_sum = np.array([
        np.log(np.sum(np.exp(lbf_all[0, :]))),
        np.log(np.sum(np.exp(lbf_all[1, :]))),
        np.log(np.sum(np.exp(lbf_all[2, :]))),
        np.log(np.sum(np.exp(lbf_all[3, :]))),
        np.log(np.sum(np.exp(lbf_all[4, :])))
    ])
    
    # Normalize to probabilities
    lbf_max = np.max(lbf_sum)
    pp = np.exp(lbf_sum - lbf_max) / np.sum(np.exp(lbf_sum - lbf_max))
    
    pp_dict = {
        'H0': pp[0],
        'H1': pp[1],
        'H2': pp[2],
        'H3': pp[3],
        'H4': pp[4]
    }
    
    print(f"\n🎯 Posterior Probabilities:")
    print(f"  H0 (No association): {pp_dict['H0']:.4f}")
    print(f"  H1 (Protein only): {pp_dict['H1']:.4f}")
    print(f"  H2 (Disease only): {pp_dict['H2']:.4f}")
    print(f"  H3 (Both, different variants): {pp_dict['H3']:.4f}")
    print(f"  H4 (Both, SAME variant): {pp_dict['H4']:.4f}")
    
    print(f"\n💡 Interpretation:")
    if pp_dict['H4'] > 0.8:
        print(f"  ✓ Strong colocalization (PP.H4 > 0.8)")
        print(f"  → Protein and disease likely share causal variant")
        print(f"  → MR result supported by colocalization")
    elif pp_dict['H4'] > 0.5:
        print(f"  • Moderate colocalization (PP.H4 > 0.5)")
        print(f"  → Some evidence for shared variant")
    elif pp_dict['H3'] > 0.5:
        print(f"  ⚠️  Different causal variants (PP.H3 > 0.5)")
        print(f"  → Likely LD confounding, not true colocalization")
        print(f"  → MR result may be spurious")
    else:
        print(f"  ⚠️  Unclear evidence")
    
    print("\n" + "="*70)
    
    return pp_dict

# Example: Colocalization analysis
print("\n\n=== Example: Colocalization Analysis ===")

# Simulate colocalization scenario
# SNPs 1-5: Background (no association)
# SNP 6: Causal for BOTH protein and disease (SHARED variant)
# SNPs 7-10: Background

n_snps_coloc = 10

# Background SNPs (null)
beta_protein_coloc = np.random.normal(0, 0.01, n_snps_coloc)
beta_disease_coloc = np.random.normal(0, 0.01, n_snps_coloc)
se_protein_coloc = np.full(n_snps_coloc, 0.02)
se_disease_coloc = np.full(n_snps_coloc, 0.02)

# Causal SNP (index 5): SAME variant affects both
beta_protein_coloc[5] = 0.15  # Strong effect on protein
beta_disease_coloc[5] = -0.045  # Effect on disease (via protein, β_causal = -0.3)

print(f"\n📊 Simulated Colocalization:")
print(f"  Causal SNP: rs{6:07d} (index 5)")
print(f"  Effect on protein: {beta_protein_coloc[5]:.3f}")
print(f"  Effect on disease: {beta_disease_coloc[5]:.3f}")
print(f"  Expected colocalization: YES (shared variant)")

# Run colocalization
pp_coloc = bayesian_colocalization(beta_protein_coloc, beta_disease_coloc, 
                                   se_protein_coloc, se_disease_coloc)
