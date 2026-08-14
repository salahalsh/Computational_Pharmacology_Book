# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.6 The Next Decade: A Synthesis (2026-2036) > 21.6.2 Modeling the Convergence
# Source file: chapter_21_section_6_the_next_decade.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

# How much of "true biology" can the field model? Start from today's capability,
# then let each of the decade's frontiers close a fraction of the REMAINING gap.
# The question the book ends on: do the frontiers add, or do they compound?
baseline = 0.20        # fraction of true biology captured in 2026
frontiers = {
    "Single-cell & spatial (21.2)": 0.40,   # each value = fraction of remaining gap it closes
    "AI / foundation models (Ch5)": 0.35,
    "Organoids & organ-chips (21.3)": 0.30,
    "Exposome layer (21.4)": 0.25,
    "Quantum & compute (21.1)": 0.20,
}

best_single = baseline + max(frontiers.values()) * (1 - baseline)
additive = min(1.0, baseline + sum(f * (1 - baseline) for f in frontiers.values()))

gap = 1 - baseline                          # compounding: each closes part of what's left
for f in frontiers.values():
    gap *= (1 - f)
compounded = 1 - gap

print(f"   2026 baseline capability        {baseline:.0%}")
print(f"   Best single frontier alone      {best_single:.0%}")
print(f"   Frontiers treated as additive   {additive:.0%}")
print(f"   Frontiers compounded (2036)     {compounded:.0%}")
print(f"   Remaining gap: {1-baseline:.0%} (2026) -> {gap:.0%} (2036), {(1-baseline)/gap:.0f}x smaller")
