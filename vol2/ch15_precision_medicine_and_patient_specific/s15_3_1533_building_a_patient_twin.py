# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 15: Precision Medicine and Patient-Specific Networks
# Section: 15.3 Digital Twins and Virtual Patient Models > 15.3.3 Building a Patient Twin
# Source file: chapter_15_section_3_digital_twins_virtual_patients.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
from scipy.integrate import odeint

def twin(par, drug=None, t=np.linspace(0, 300, 600)):
    """Patient digital twin: tissue damage D driven by cytokine (Cy) and oxidative (Ox) sources.
    Drug A targets cytokine production; Drug B targets oxidative production."""
    pcy, pox, k, r = par["pcy"], par["pox"], par["k"], par["r"]
    if drug == "A": pcy *= 0.2
    if drug == "B": pox *= 0.2
    def ode(y, t):
        Cy, Ox, D = y
        return [pcy - k*Cy, pox - k*Ox, 0.5*Cy + 0.5*Ox - r*D]
    return odeint(ode, [0, 0, 0], t)[-1, 2]     # steady-state damage

# Two patients calibrated to different dominant mechanisms
patients = {
    "Patient 1 (cytokine-driven)":  {"pcy": 6.0, "pox": 1.0, "k": 1.0, "r": 0.5},
    "Patient 2 (oxidative-driven)": {"pcy": 1.0, "pox": 6.0, "k": 1.0, "r": 0.5},
}
for name, par in patients.items():
    untreated, dA, dB = twin(par), twin(par, "A"), twin(par, "B")
    best = "Drug A (anti-cytokine)" if dA < dB else "Drug B (antioxidant)"
    print(f"{name}: untreated={untreated:.2f}  +DrugA={dA:.2f}  +DrugB={dB:.2f}  -> optimal: {best}")
