# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.1 Pathophysiology of MAFLD/NAFLD > 12.1.7 A Quantitative Systems View of the Multiple-Hit Model
# Source file: chapter_12_section_1_mafld_pathophysiology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Runs standalone. Requires: numpy, scipy. No random number generator is used.
# numpy was used but never imported in the first published version, so the
# listing stopped with NameError: name 'np' is not defined on line 22.
#
# The loop's "<-- bistable" marker never fired, because the sweep ran at lipid
# loads 0.2 to 1.4 and the bistable window is an order of magnitude lower, at
# roughly 0.018 to 0.032. The sweep now spans the fold, so the model
# demonstrates the switch the section describes instead of asserting it.

import numpy as np
from scipy.integrate import odeint

def nash_progression(state, t, lipid_load):
    """Minimal L(ipotoxicity)-R(OS/stress)-I(nflammation) feedback model."""
    L, R, I = state
    # Lipotoxicity driven by external lipid load, cleared by adaptation
    dL = lipid_load + 0.3 * R - 0.8 * L
    # Stress amplified by lipotoxicity and inflammation (feed-forward)
    dR = 0.9 * L + 0.6 * I - 1.0 * R
    # Inflammation is a saturating (Hill) response to stress, plus a logistic
    # self term. Taken alone the self term is net decay at every I > 0, since
    #   0.5*I*(1 - I) - 0.7*I = -I*(0.2 + 0.5*I) < 0
    # which looks as though it rules bistability out. It does not, and the
    # reason is worth following: R is not an independent input. Solving the
    # first two equations at steady state gives R = 1.70*lipid_load + 0.91*I,
    # so the Hill term is a SIGMOID IN I, and the loop supplies exactly the
    # cooperative self-activation the I equation lacks on its own. Three
    # steady states therefore exist over a narrow range of load. Read the
    # motif in the feedback structure, not in any single line of it.
    dI = (1.2 * R**2) / (1.0 + R**2) + 0.5 * I * (1 - I) - 0.7 * I
    return [dL, dR, dI]

# Integrate long enough to reach steady state, and from two far-apart starts.
t = np.linspace(0, 400, 4000)
print("Steady-state inflammation vs lipid load:")
two_states_found = False
# Spanning the fold: below ~0.018 only the low state exists, above ~0.032
# only the high state, and between them both are stable.
for load in [0.010, 0.018, 0.025, 0.032, 0.060, 0.200]:
    # low and high initial conditions probe for two stable states
    low  = odeint(nash_progression, [0.1, 0.1, 0.05], t, args=(load,))[-1, 2]
    high = odeint(nash_progression, [1.0, 1.0, 0.90], t, args=(load,))[-1, 2]
    separate = abs(high - low) > 0.2
    two_states_found |= separate
    verdict = "two stable states" if separate else "same state from both starts"
    print(f"  lipid load={load:.3f}: I_low={low:.2f}, I_high={high:.2f}"
          f"  ({verdict})")

print("\nBistability test:", "PASSED" if two_states_found else "NOT FOUND")
if two_states_found:
    print("  Two stable states coexist over roughly 0.018 to 0.032, so the "
          "model shows a")
    print("  threshold and hysteresis: once inflammation is pushed to the "
          "upper branch,")
    print("  lowering the load back into the window does not bring it down "
          "again. That is")
    print("  the irreversibility the multiple-hit account describes.")
    print("  The window is NARROW, about 1.5% of the load axis, and it moves "
          "with every")
    print("  coefficient above. Treat its width as a property of these chosen "
          "numbers, not")
    print("  as a measured feature of disease.")
else:
    print("  No two-state region was found at the loads swept. Widen the "
          "sweep before")
    print("  concluding the model is monostable: the window here spans about "
          "0.014 units,")
    print("  so a coarse grid steps straight over it.")
