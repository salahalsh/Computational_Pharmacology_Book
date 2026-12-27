# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.2 Tumor-Immune Interaction Networks > 14.2.4 Finding the Rate-Limiting Step
# Source file: chapter_14_section_2_tumor_immune_interaction_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# WHAT THIS LISTING CAN AND CANNOT SHOW
#
# A pure product model has no rate-limiting step, and that is a property of
# the model rather than of the tumour. If output is the product of all seven
# efficiencies then d ln(output) / d ln(e_s) = 1 for EVERY step: a 20% relative
# gain anywhere multiplies the output by exactly 1.20. The code below prints
# those elasticities so the reader can see all seven come out at 1.
#
# What the fold-improvement table actually ranks is HEADROOM to a common
# ceiling. Raising step s to 0.9 multiplies the output by 0.9 / e_s, so the
# ranking is an exact restatement of the efficiencies that were typed in, and
# min() on the next line has already announced the winner. Headroom is a real
# and clinically useful quantity, because a step at 0.30 can triple while one
# at 0.80 cannot gain more than 12%, but it is not a bottleneck.
#
# A bottleneck needs a model in which one step can CAP the flux, so that
# improving another step returns nothing. The second half of this listing adds
# capacities and shows that behaviour, which the product model cannot produce.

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
lowest = min(efficiency.values())
tied = [s for s in steps if efficiency[s] == lowest]
print(f"baseline anti-tumor output = {base:.4f}")
# min() returns only the first of a tie and so hides the second impaired step
print(f"least efficient step(s): {', '.join(tied)} (efficiency {lowest:.2f})\n")

print("Raising each step to 0.9, with the elasticity beside it:")
print(f"  {'step':<17}{'eff':>5}{'output x':>10}{'= 0.9/eff':>11}"
      f"{'elasticity':>12}")
for s in steps:
    improved = dict(efficiency)
    improved[s] = 0.9
    fold = cycle_output(improved) / base
    bumped = dict(efficiency)
    bumped[s] = efficiency[s] * 1.01          # +1% relative
    elast = (cycle_output(bumped) / base - 1) / 0.01
    print(f"  {s:<17}{efficiency[s]:>5.2f}{fold:>10.3f}{0.9/efficiency[s]:>11.3f}"
          f"{elast:>12.2f}")
print("\n  Every elasticity is 1, so the product model ranks nothing: the")
print("  column above is 0.9/eff and therefore just the inputs, sorted.")
print("  Read it as headroom to a common ceiling, not as a bottleneck.\n")

# ---------------------------------------------------------------------------
# A model that CAN have a rate-limiting step: finite capacity per stage.
#
# Each stage passes a fraction of what reaches it, but cannot process more than
# its capacity in absolute terms. Lymph-node priming saturates; so does the
# number of T cells a vessel bed will admit. Flux is then
#     out_s = min(in_s * e_s, capacity_s)
# and a stage whose capacity binds truncates everything upstream of it.

capacity = {"antigen_release": 1e9, "presentation": 1e9, "priming": 0.020,
            "trafficking": 1e9, "infiltration": 1e9, "recognition": 1e9,
            "killing": 1e9}
SUPPLY = 1.0


def cycle_flux(eff, cap, supply=SUPPLY):
    """Flux through the chain, and the stages where capacity binds."""
    flux, binding = supply, []
    for s in steps:
        passed = flux * eff[s]
        if cap[s] < passed:
            binding.append(s)
            passed = cap[s]
        flux = passed
    return flux, binding


flux0, binding0 = cycle_flux(efficiency, capacity)
print("With a priming capacity of 0.020:")
print(f"  flux = {flux0:.4f}; capacity binds at: {', '.join(binding0) or 'nowhere'}")
print("\n  Gain from raising each step to 0.9 under the capacity model:")
gains = {}
for s in steps:
    improved = dict(efficiency)
    improved[s] = 0.9
    gains[s] = cycle_flux(improved, capacity)[0] / flux0
    print(f"    fix {s:<17}: flux x{gains[s]:.3f}")

order_cap = sorted(steps, key=lambda s: -gains[s])
order_eff = sorted(steps, key=lambda s: efficiency[s])
print(f"\n  ranked by gain      : {', '.join(order_cap[:4])} ...")
print(f"  ranked by efficiency: {', '.join(order_eff[:4])} ...")
print(f"  same ordering? {order_cap == order_eff}")
# Say which steps those are by position, rather than asserting it: everything
# at or above the binding stage is truncated, everything below it still pays.
cut = steps.index(binding0[0])
dead = [s for s in steps[:cut + 1]]
live = [s for s in steps[cut + 1:]]
print(f"\n  No gain at all from: {', '.join(dead)}")
print(f"  Gain still available from: {', '.join(live)}")
print("  Everything at or upstream of the binding stage is truncated there, so")
print("  its efficiency cannot reach the output. Note that INFILTRATION, the")
print("  other step at 0.30, lies downstream and so still pays its full 3x:")
print("  being inefficient and being rate-limiting are different properties.")

# To unbind the cap it must exceed what the stage would otherwise pass, which
# is computed here rather than guessed, because a cap that is merely larger is
# still a cap.
arriving = SUPPLY
for s in steps[:cut]:
    arriving *= efficiency[s]
would_pass = arriving * efficiency[binding0[0]]
improved_cap = dict(capacity)
improved_cap[binding0[0]] = would_pass * 1.2
flux1, binding1 = cycle_flux(efficiency, improved_cap)
print(f"\n  The stage would pass {would_pass:.3f} uncapped, so a capacity of "
      f"{improved_cap[binding0[0]]:.3f} lifts it:")
print(f"    flux x{flux1/flux0:.3f}, now binding at: "
      f"{', '.join(binding1) or 'nowhere'}")
imp2 = dict(efficiency); imp2["presentation"] = 0.9
flux2 = cycle_flux(imp2, improved_cap)[0]
print(f"  Only now does an upstream fix pay: presentation as well gives "
      f"flux x{flux2/flux0:.3f}")
print(f"  (against x{cycle_flux(imp2, capacity)[0]/flux0:.3f} for the same fix "
      f"while the cap was still in place)")
print("\nThe numbers above are illustrative. The transferable point is that")
print("'rate-limiting' requires a model where one stage can cap the flux, and")
print("that in a pure product model every stage is equally limiting.")
