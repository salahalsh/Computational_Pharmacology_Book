# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.5 Mendelian Randomization for Drug Target Validation > 8.5.7 Python Implementation: Colocalization Analysis
# Source file: section_8_5_mendelian_randomization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from scipy.special import logsumexp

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
    
    # Approximate Bayes Factors (Wakefield 2009), in logs throughout.
    #   r     = V / (V + SE^2)                     shrinkage factor
    #   lABF  = 0.5*log(1 - r) + 0.5*r*Z^2,  Z = beta/SE
    # Equivalently sqrt(SE^2/(SE^2+V)) * exp(beta^2/(2*SE^2) - beta^2/(2*(SE^2+V))).
    # An earlier version wrote the prefactor as sqrt(V/(V+SE^2)) and put those two
    # exponent terms the other way round, which makes the exponent negative: the
    # stronger the signal, the smaller the factor. Every posterior then collapsed
    # onto H0.

    W = 0.2  # Prior SD for effect size
    V = W**2

    def log_abf(beta, se):
        r = V / (V + se**2)
        z = beta / se
        return 0.5 * np.log(1.0 - r) + 0.5 * r * z**2

    labf_protein = log_abf(beta_protein, se_protein)
    labf_disease = log_abf(beta_disease, se_disease)

    # Support for each hypothesis, summed over variants (coloc's S0..S4).
    # H0 is a single term, not one per variant: summing it n_snps times inflates
    # it by that factor.
    #   S0 = 1
    #   S1 = p1  * sum_i ABFp_i
    #   S2 = p2  * sum_i ABFd_i
    #   S3 = p1*p2 * sum_{i != j} ABFp_i * ABFd_j      (DIFFERENT variants)
    #   S4 = p12 * sum_i ABFp_i * ABFd_i               (the SAME variant)
    # The H3 sum runs over ordered pairs of distinct variants, and
    # sum_{i!=j} A_i B_j = (sum A)(sum B) - sum_i A_i B_i. The earlier version
    # accumulated it per variant and divided by the shared prior p12, which is
    # neither of those quantities.
    lse = lambda a: logsumexp(np.asarray(a))

    l_sum_p = lse(labf_protein)
    l_sum_d = lse(labf_disease)
    l_same  = lse(labf_protein + labf_disease)

    lbf_h0 = 0.0
    lbf_h1 = np.log(p1) + l_sum_p
    lbf_h2 = np.log(p2) + l_sum_d
    # log((sum A)(sum B) - sum A_i B_i), kept stable by factoring out the product
    diff = l_sum_p + l_sum_d + np.log1p(-np.exp(min(l_same - (l_sum_p + l_sum_d), -1e-12)))
    lbf_h3 = np.log(p1) + np.log(p2) + diff
    lbf_h4 = np.log(p12) + l_same

    lbf_sum = np.array([lbf_h0, lbf_h1, lbf_h2, lbf_h3, lbf_h4])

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
beta_disease_coloc = np.random.normal(0, 0.003, n_snps_coloc)
se_protein_coloc = np.full(n_snps_coloc, 0.02)
# The disease GWAS is the larger study, so its standard error is smaller. This
# matters for what the example can show. With both SEs at 0.02 the disease
# signal sits at Z = -0.045/0.02 = -2.25, which is not a GWAS signal, and
# coloc then correctly returns H1 (protein only) rather than the shared variant
# the example claims to simulate. At 0.006 the disease signal reaches Z = -7.5,
# comparable to the protein's, while the ratio -0.045/0.15 still gives the
# intended causal effect of -0.3.
se_disease_coloc = np.full(n_snps_coloc, 0.006)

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
