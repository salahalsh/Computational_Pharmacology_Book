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
# This line is character-for-character identical to responder_rx above, and
# deliberately so: FULL engraftment means the transplanted community IS the
# responder community, so the sixfold rescue printed below is that assumption
# read back out, not a result the model derives. The sweep at the end makes
# the assumption visible by varying it, which is better than swapping one
# invented number for another.
fmt_rx          = cycle(base, microbiome=1.0, checkpoint_blockade=True)

print(f"responder microbiome, no drug          : {responder_norx:.4f}")
print(f"non-responder microbiome + checkpoint  : {nonresponder_rx:.4f}")
print(f"responder microbiome + checkpoint      : {responder_rx:.4f}")
print(f"FMT (full engraftment) + checkpoint   : {fmt_rx:.4f}")
print(f"\nFMT rescue vs non-responder: {fmt_rx/nonresponder_rx:.1f}x")

# How much of the rescue survives incomplete engraftment? The headline figure
# assumes the transplant restores responder-level function exactly. It does not
# in practice, and section 14.5 says so: "not every responder's stool works in
# every recipient". Nothing below is measured. It shows how hard the conclusion
# leans on that single input.
print("\nRescue vs engraftment (fraction of responder-level function restored):")
for frac in (0.4, 0.55, 0.7, 0.85, 1.0):
    rx = cycle(base, microbiome=frac, checkpoint_blockade=True)
    note = "  <-- no transplant" if frac == 0.4 else ""
    print(f"  engraftment={frac:.2f}: output={rx:.4f}, "
          f"{rx / nonresponder_rx:.1f}x the non-responder{note}")
print("  The sixfold figure is the value at the right-hand end. Read it as this "
      "model's\n  ceiling, not as its prediction.")
