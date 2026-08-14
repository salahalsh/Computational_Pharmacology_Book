# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.5 Microbiome-Immune-Drug Networks > 14.5.3 The Microbiome as a Cycle Modulator
# Source file: chapter_14_section_5_microbiome_immune_drug_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

steps = ["antigen_release", "presentation", "priming", "trafficking",
         "infiltration", "recognition", "killing"]

# Baseline: the killing step is braked by a checkpoint (killing efficiency low).
base = {"antigen_release": 0.8, "presentation": 0.7, "priming": 0.7,
        "trafficking": 0.7, "infiltration": 0.6, "recognition": 0.7, "killing": 0.3}

def cycle(eff, microbiome=1.0, checkpoint_blockade=False):
    """Cancer-immunity cycle output; the microbiome scales DC-dependent steps."""
    e = dict(eff)
    e["presentation"] *= microbiome     # gut bacteria license antigen-presenting cells
    e["priming"]      *= microbiome     # and support T-cell priming
    if checkpoint_blockade:
        e["killing"] = 0.9              # blockade releases the killing-step brake
    out = 1.0
    for s in steps:
        out *= e[s]
    return out

responder_norx  = cycle(base, microbiome=1.0)
nonresponder_rx = cycle(base, microbiome=0.4, checkpoint_blockade=True)
responder_rx    = cycle(base, microbiome=1.0, checkpoint_blockade=True)
fmt_rx          = cycle(base, microbiome=1.0, checkpoint_blockade=True)  # FMT restores microbiome

print(f"responder microbiome, no drug          : {responder_norx:.4f}")
print(f"non-responder microbiome + checkpoint  : {nonresponder_rx:.4f}")
print(f"responder microbiome + checkpoint      : {responder_rx:.4f}")
print(f"FMT (restored microbiome) + checkpoint : {fmt_rx:.4f}")
print(f"\nFMT rescue vs non-responder: {fmt_rx/nonresponder_rx:.1f}x")
