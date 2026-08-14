# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.2 Network Modeling of Liver Metabolism > 12.2.4 Computational Implementation: Building and Analyzing the Hepatic Network
# Source file: chapter_12_section_2_network_modeling_liver_metabolism.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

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
    """Predict steatosis change from inhibiting each candidate target."""
    candidates = candidates or [n for n in G.nodes()
                                if G.out_degree(n) > 0 and n != output]
    rows = []
    for tgt in candidates:
        act = signed_propagation(G, {tgt: -1.0})   # -1 = pharmacological inhibition
        rows.append((tgt, act.get(output, 0.0)))
    res = pd.DataFrame(rows, columns=["inhibited_target", "steatosis_effect"])
    return res.sort_values("steatosis_effect")     # most negative = most anti-steatotic

ko = knockout_screen(G, candidates=["SREBP1c","ACC","FAS","SCD1","DGAT2","CD36",
                                    "PPARa","DNL_flux","ChREBP"])
print("\nPredicted steatosis effect of inhibiting each target "
      "(negative = reduces steatosis):")
print(ko.round(3).to_string(index=False))
