# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.1 Pathophysiology of MAFLD/NAFLD > 12.1.7 A Quantitative Systems View of the Multiple-Hit Model
# Source file: chapter_12_section_1_mafld_pathophysiology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy.integrate import odeint

def nash_progression(state, t, lipid_load):
    """Minimal L(ipotoxicity)-R(OS/stress)-I(nflammation) feedback model."""
    L, R, I = state
    # Lipotoxicity driven by external lipid load, cleared by adaptation
    dL = lipid_load + 0.3 * R - 0.8 * L
    # Stress amplified by lipotoxicity and inflammation (feed-forward)
    dR = 0.9 * L + 0.6 * I - 1.0 * R
    # Inflammation is a saturating (Hill) response to stress with self-amplification
    dI = (1.2 * R**2) / (1.0 + R**2) + 0.5 * I * (1 - I) - 0.7 * I
    return [dL, dR, dI]

t = np.linspace(0, 40, 400)
print("Steady-state inflammation vs lipid load (bistable switch):")
for load in [0.2, 0.5, 0.8, 1.1, 1.4]:
    # low and high initial conditions probe for two stable states
    low  = odeint(nash_progression, [0.1, 0.1, 0.05], t, args=(load,))[-1, 2]
    high = odeint(nash_progression, [1.0, 1.0, 0.90], t, args=(load,))[-1, 2]
    bistable = "  <-- bistable" if abs(high - low) > 0.2 else ""
    print(f"  lipid load={load:.1f}: I_low={low:.2f}, I_high={high:.2f}{bistable}")
