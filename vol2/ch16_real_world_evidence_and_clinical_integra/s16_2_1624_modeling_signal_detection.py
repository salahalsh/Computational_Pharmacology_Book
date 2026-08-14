# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.2 Pharmacovigilance and Adverse Drug Reaction Networks > 16.2.4 Modeling Signal Detection
# Source file: chapter_16_section_2_pharmacovigilance_adr_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from collections import defaultdict

rng = np.random.default_rng(8)
drugs  = ["DrugX", "DrugY", "DrugZ", "DrugW"]
events = ["Hepatitis", "Jaundice", "Rash", "Headache", "Nausea", "Fatigue"]
di = {d: i for i, d in enumerate(drugs)}; ei = {e: i for i, e in enumerate(events)}

# Uniform background co-reporting; DrugX carries a TRUE hepatobiliary syndrome
N = rng.poisson(120, (len(drugs), len(events)))
N[di["DrugX"], ei["Hepatitis"]] += 260
N[di["DrugX"], ei["Jaundice"]]  += 180
total = N.sum()

def ror(d, e):                                    # reporting odds ratio + lower 95% CI
    a = N[di[d], ei[e]]; row = N[di[d]].sum(); col = N[:, ei[e]].sum()
    b, c, dd = row - a, col - a, total - row - col + a
    r  = (a * dd) / (b * c)
    lo = np.exp(np.log(r) - 1.96 * np.sqrt(1/a + 1/b + 1/c + 1/dd))
    return r, lo

signals = [(d, e, ror(d, e)[0]) for d in drugs for e in events if ror(d, e)[1] > 1.5]
print("Drug -> adverse-event signal network (ROR lower 95% CI above 1.5, a conservative cutoff):")
for d, e, r in sorted(signals, key=lambda s: -s[2]):
    print(f"  {d} --[ROR={r:.1f}]--> {e}")

byd = defaultdict(list)
for d, e, _ in signals: byd[d].append(e)
for d, evs in byd.items():
    if len(evs) >= 2:
        print(f"\nSyndrome flagged: {d} -> {evs}")
