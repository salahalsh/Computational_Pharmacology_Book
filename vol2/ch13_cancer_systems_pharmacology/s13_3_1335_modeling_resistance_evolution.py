# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.3 Drug Resistance as Network Rewiring > 13.3.5 Modeling Resistance Evolution
# Source file: chapter_13_section_3_drug_resistance_network_rewiring.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def step(S, R, drug, g=0.03, K=1e10, cost=0.3, kill=0.06, dt=1.0):
    """One time step of sensitive (S) / resistant (R) competition.
    drug: 1 = on, 0 = off. Resistant cells pay a growth cost and evade killing."""
    N = S + R
    dS = S * (g * (1 - N/K) - kill*drug)
    dR = R * (g * (1 - cost) * (1 - N/K))
    return max(S + dS*dt, 0.0), max(R + dR*dt, 0.0)

def run(strategy, days=1200, S0=8e9, R0=1e7):
    S, R = S0, R0
    start = S0 + R0
    drug, ttp = 1.0, None
    for t in range(days):
        N = S + R
        if strategy == "continuous":
            drug = 1.0
        elif strategy == "adaptive":                 # dose high, pause when burden halves
            if N >= start:      drug = 1.0
            elif N <= 0.5*start: drug = 0.0
        S, R = step(S, R, drug)
        if (S + R) >= 1.2*start and ttp is None:      # progression = 20% above baseline
            ttp = t
    return ttp

for strat in ["continuous", "adaptive"]:
    ttp = run(strat)
    print(f"{strat:11s} time to progression = {ttp} days")
