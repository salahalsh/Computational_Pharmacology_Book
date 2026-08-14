# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.1 Pathophysiology of MAFLD/NAFLD > 12.1.7 A Quantitative Systems View of the Multiple-Hit Model
# Source file: chapter_12_section_1_mafld_pathophysiology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def hepatic_lipid_balance(insulin_resistance=0.0, fructose=0.0, export_impair=0.0):
    """Steady-state hepatic triglyceride load from lipid fluxes (arbitrary units).
    insulin_resistance, fructose, export_impair in [0,1]."""
    # --- Inputs (per section 12.1.2 baseline proportions) ---
    dietary = 0.15
    adipose = 0.60 * (1 + 1.5 * insulin_resistance)     # IR de-represses lipolysis
    dnl     = 0.25 * (1 + 1.2 * insulin_resistance + 1.8 * fructose)  # SREBP-1c/ChREBP
    influx  = dietary + adipose + dnl
    # --- Disposal ---
    beta_oxidation = 0.55 * (1 - 0.4 * insulin_resistance)  # IR/ROS blunt PPARa oxidation
    vldl_export    = 0.45 * (1 - 0.6 * export_impair)       # ER stress lowers ApoB100
    disposal = beta_oxidation + vldl_export
    steatosis = influx / disposal                          # >1 => net accumulation
    return {"influx": influx, "disposal": disposal, "steatosis_index": steatosis}

for label, ir, fr, ex in [("Healthy", 0.0, 0.0, 0.0),
                          ("IR + high fructose", 0.7, 0.6, 0.0),
                          ("IR + ER-stress export block", 0.7, 0.2, 0.6)]:
    r = hepatic_lipid_balance(ir, fr, ex)
    print(f"{label:32s} influx={r['influx']:.2f} disposal={r['disposal']:.2f} "
          f"steatosis index={r['steatosis_index']:.2f}")
