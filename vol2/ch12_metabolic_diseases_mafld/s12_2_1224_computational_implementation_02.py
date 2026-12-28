# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.2 Network Modeling of Liver Metabolism > 12.2.4 Computational Implementation: Building and Analyzing the Hepatic Network
# Source file: chapter_12_section_2_network_modeling_liver_metabolism.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: networkx, pandas, numpy, and the hepatic network G built by
# s12_2_1224_computational_implementation.py. In the book the two listings run
# in one session; the guard below rebuilds G from the sibling file so this one
# also runs on its own (it then reprints that listing's output first).
#
# No random number generator is used. The propagation is a fixed number of
# deterministic sweeps, so the table below is byte-identical on every run.
#
# DO NOT retune steps, the tanh gain, or the edge list without re-rendering
# Figure 12.2B: the figure's bars and its caption are the numbers this file
# prints.

import numpy as np
import pandas as pd

try:
    G, pd, np
except NameError:                       # standalone run
    import runpy
    from pathlib import Path
    _prev = Path(__file__).with_name("s12_2_1224_computational_implementation.py")
    _ns = runpy.run_path(str(_prev))
    G, pd, np = _ns["G"], _ns["pd"], _ns["np"]

def signed_propagation(G, perturbation, steps=6):
    """Propagate a signed perturbation through the directed network.
    perturbation: {node: +1 (activate) / -1 (inhibit)}. Returns node activities."""
    activity = {n: 0.0 for n in G.nodes()}
    activity.update(perturbation)
    for _ in range(steps):
        nxt = dict(activity)
        for node in G.nodes():
            if node in perturbation:
                continue                      # clamp the perturbed node
            inflow = sum(activity[u] * G[u][node]["sign"] for u in G.predecessors(node))
            nxt[node] = np.tanh(0.5 * inflow) # bounded, monotone transfer
        activity = nxt
    return activity

def knockout_screen(G, output="Steatosis", candidates=None):
    """Predict steatosis change from inhibiting each candidate target.

    out_degree is reported alongside the effect. A candidate with out_degree 0
    is a leaf of the curated edge list: nothing downstream reads its state, so
    inhibiting it cannot move the output and the screen must return exactly
    0.000. That zero is a property of the knowledge base, not a prediction of
    no effect, and the reader needs to be able to tell the two apart.
    """
    candidates = candidates or [n for n in G.nodes()
                                if G.out_degree(n) > 0 and n != output]
    rows = []
    for tgt in candidates:
        act = signed_propagation(G, {tgt: -1.0})   # -1 = pharmacological inhibition
        rows.append((tgt, G.out_degree(tgt), act.get(output, 0.0)))
    res = pd.DataFrame(rows, columns=["inhibited_target", "out_degree",
                                      "steatosis_effect"])
    return res.sort_values("steatosis_effect")     # most negative = most anti-steatotic

ko = knockout_screen(G, candidates=["SREBP1c","ACC","FAS","SCD1","DGAT2","CD36",
                                    "PPARa","DNL_flux","ChREBP"])
print("\nPredicted steatosis effect of inhibiting each target "
      "(negative = reduces steatosis):")
print(ko.round(3).to_string(index=False))

# Make the structural zeros loud instead of letting them read as findings.
leaves = ko.loc[ko["out_degree"] == 0, "inhibited_target"].tolist()
if leaves:
    print("\nNot evaluable on this edge list (out-degree 0, effect fixed at "
          f"0.000): {', '.join(leaves)}")
    print("  SCD1 is a leaf because section 12.2.1 curates SREBP1c -> SCD1 and "
          "stops there.")
    print("  Biologically SCD1 is not a dead end: the monounsaturated fatty "
          "acids it makes are")
    print("  preferred substrates for DGAT2-mediated triglyceride synthesis, "
          "so a fuller edge")
    print("  list would carry SCD1 -> DNL_flux or SCD1 -> Steatosis and SCD1 "
          "would score with")
    print("  the other lipogenic nodes. The gap is in the curated network, not "
          "in the screen.")
    print("  Left as is on purpose: Figure 12.2B and its caption report these "
          "exact values.")
