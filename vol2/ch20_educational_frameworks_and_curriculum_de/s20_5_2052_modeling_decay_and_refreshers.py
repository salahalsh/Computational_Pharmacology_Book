# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.5 Continuing Education and Lifelong Learning > 20.5.2 Modeling Decay and Refreshers
# Source file: chapter_20_section_5_continuing_education.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

MONTHS, tau0 = 24, 5.0                       # decay constant in months

def decay_only():
    return [np.exp(-t / tau0) for t in range(MONTHS + 1)]

def with_ce(interval=6, boost=0.45, spacing=1.15):
    k, tau, since = 1.0, tau0, 0
    traj = [k]
    for t in range(1, MONTHS + 1):
        k *= np.exp(-1 / tau)                 # a month of forgetting
        since += 1
        if since == interval:                 # CE refresher
            k = min(1.0, k + boost)           # restore knowledge
            tau *= spacing                    # spacing effect: slower future decay
            since = 0
        traj.append(k)
    return traj

no_ce, ce = decay_only(), with_ce()
print(f"{'month':>6} {'no CE':>7} {'with CE':>9}")
for t in [0, 5, 6, 12, 24]:
    print(f"{t:>6} {no_ce[t]:>6.0%} {ce[t]:>9.0%}")
print(f"After 24 months: no CE -> {no_ce[-1]:.0%} retained; periodic CE -> {ce[-1]:.0%} retained")
