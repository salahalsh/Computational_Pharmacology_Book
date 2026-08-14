# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.3 Hands-On Training: Computational Labs and Workshops > 20.3.2 Modeling Skill Acquisition
# Source file: chapter_20_section_3_hands_on_training.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

rate_passive = 0.03      # watching lectures / reading
rate_active  = 0.09      # hands-on: writing code, running real analyses (deliberate practice)

def skill(hours, rate):
    return 1 - np.exp(-rate * hours)

print(f"{'practice hrs':>12} {'passive':>9} {'hands-on':>10}")
for h in [5, 10, 20, 40]:
    print(f"{h:>12} {skill(h, rate_passive):>8.0%} {skill(h, rate_active):>9.0%}")

THRESHOLD = 0.80         # skill to independently complete a real network analysis
h_pass = -np.log(1 - THRESHOLD) / rate_passive
h_act  = -np.log(1 - THRESHOLD) / rate_active
print(f"\nHours to competence (>= {THRESHOLD:.0%}): passive {h_pass:.0f}h, hands-on {h_act:.0f}h "
      f"({h_pass/h_act:.1f}x faster)")
