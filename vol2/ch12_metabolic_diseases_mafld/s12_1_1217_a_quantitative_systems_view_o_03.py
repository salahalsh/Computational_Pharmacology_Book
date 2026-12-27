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
# The header of the printed output used to announce a "bistable switch" and
# the loop carried a "<-- bistable" marker. Neither is true of this model at
# these parameters: both initial conditions converge to the same steady state
# at every lipid load, so the marker never fired and the label was false. The
# output below now reports what the model does, and the comment on the
# inflammation equation records why.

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
    # self term. Note what those coefficients do together: for any I > 0,
    #   0.5*I*(1 - I) - 0.7*I = -I*(0.2 + 0.5*I) < 0
    # so the "self-amplification" is net decay at every level of I, and the
    # only positive drive is the Hill term in R, which is always on and has no
    # threshold. A system driven by an always-on input with purely decaying
    # self-feedback has one steady state. Bistability needs cooperative
    # self-activation, the motif dI = basal + a*I**2/(k**2 + I**2) - d*I; that
    # is a change to the model's structure, not a retuning, so it is left for
    # the author to decide rather than made here.
    dI = (1.2 * R**2) / (1.0 + R**2) + 0.5 * I * (1 - I) - 0.7 * I
    return [dL, dR, dI]

# Integrate long enough to reach steady state, and from two far-apart starts.
t = np.linspace(0, 400, 4000)
print("Steady-state inflammation vs lipid load:")
two_states_found = False
for load in [0.2, 0.5, 0.8, 1.1, 1.4]:
    # low and high initial conditions probe for two stable states
    low  = odeint(nash_progression, [0.1, 0.1, 0.05], t, args=(load,))[-1, 2]
    high = odeint(nash_progression, [1.0, 1.0, 0.90], t, args=(load,))[-1, 2]
    separate = abs(high - low) > 0.2
    two_states_found |= separate
    verdict = "two stable states" if separate else "same state from both starts"
    print(f"  lipid load={load:.1f}: I_low={low:.2f}, I_high={high:.2f}"
          f"  ({verdict})")

print("\nBistability test:", "PASSED" if two_states_found else "NOT FOUND")
if not two_states_found:
    print("  At these parameters the model is monostable: inflammation rises "
          "smoothly and")
    print("  reversibly with lipid load, with no threshold and no hysteresis. "
          "Read the output")
    print("  as a graded dose-response, not as the irreversible switch the "
          "multiple-hit model")
    print("  describes. See the comment on the dI equation for the structural "
          "reason.")
