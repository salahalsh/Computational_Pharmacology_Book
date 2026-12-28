# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.4 The Druggable Target Landscape and Emerging Therapeutics for MAFLD > 12.4.6 Computational Target-Drug Network Mapping and Combination Design
# Source file: chapter_12_section_4_druggable_targets_therapeutics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def complementarity(coverage, drug_a, drug_b):
    """Combined module coverage under a saturating (independent-action) union."""
    a, b = coverage.loc[drug_a], coverage.loc[drug_b]
    combined = 1 - (1 - a) * (1 - b)          # probabilistic OR per module
    return combined, combined.sum() - coverage.sum(axis=1).max()

def bliss_combination(effect_a, effect_b):
    """Bliss independence expected combined effect (fractional response 0-1)."""
    return effect_a + effect_b - effect_a * effect_b

# Rank all drug pairs by total complementary module coverage
pairs = []
drugs = list(coverage.index)
for i in range(len(drugs)):
    for j in range(i+1, len(drugs)):
        combined, gain = complementarity(coverage, drugs[i], drugs[j])
        pairs.append((drugs[i], drugs[j], combined.sum()))
top = pd.DataFrame(pairs, columns=["drug_A","drug_B","combined_coverage"]) \
        .sort_values("combined_coverage", ascending=False).head(5)
print("Top complementary combinations by total module coverage:")
print(top.round(2).to_string(index=False))

# Illustrative Bliss expectation: resmetirom (lipid/oxidation) + GLP-1 (insulin/weight)
print("\nBliss-independent expected response, resmetirom + GLP-1:")
for module, ea, eb in [("lipogenesis",0.55,0.30),
                       ("insulin_signaling",0.15,0.55),
                       ("beta_oxidation",0.60,0.20)]:
    print(f"  {module:18s}: {bliss_combination(ea, eb):.2f} "
          f"(single agents {ea}, {eb})")
