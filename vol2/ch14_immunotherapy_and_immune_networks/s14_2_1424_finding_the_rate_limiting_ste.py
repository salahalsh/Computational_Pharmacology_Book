# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.2 Tumor-Immune Interaction Networks > 14.2.4 Finding the Rate-Limiting Step
# Source file: chapter_14_section_2_tumor_immune_interaction_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

steps = ["antigen_release", "presentation", "priming", "trafficking",
         "infiltration", "recognition", "killing"]

# A "cold" tumor: presentation impaired (HLA loss) and infiltration low.
efficiency = {"antigen_release": 0.8, "presentation": 0.3, "priming": 0.7,
              "trafficking": 0.6, "infiltration": 0.3, "recognition": 0.7,
              "killing": 0.5}

def cycle_output(eff):
    """Overall anti-tumor output = product of step efficiencies (a pipeline)."""
    out = 1.0
    for s in steps:
        out *= eff[s]
    return out

base = cycle_output(efficiency)
bottleneck = min(efficiency, key=efficiency.get)
print(f"baseline anti-tumor output = {base:.4f}")
print(f"rate-limiting step: {bottleneck} (efficiency {efficiency[bottleneck]:.2f})\n")

print("Fold-improvement from raising each step to 0.9:")
for s in steps:
    improved = dict(efficiency); improved[s] = 0.9
    print(f"  fix {s:16s}: output x{cycle_output(improved)/base:.2f}")
