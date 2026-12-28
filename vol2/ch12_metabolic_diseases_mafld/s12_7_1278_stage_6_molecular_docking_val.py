# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 12: Metabolic Diseases: MAFLD
# Section: 12.7 Integrated Case Study: Network Pharmacology of a Multi-Herb TCM Formula for MAFLD > 12.7.8 Stage 6: Molecular Docking Validation
# Source file: chapter_12_section_7_tcm_formula_case_study.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd

import subprocess, itertools, re

def dock_pair(receptor_pdbqt, ligand_pdbqt, center, box=(20,20,20), exhaustiveness=8):
    """Run AutoDock Vina for one receptor-ligand pair; return best affinity (kcal/mol).
    Requires 'vina' on PATH and prepared .pdbqt inputs (see Chapter 9, section 9.2)."""
    cmd = ["vina", "--receptor", receptor_pdbqt, "--ligand", ligand_pdbqt,
           "--center_x", str(center[0]), "--center_y", str(center[1]),
           "--center_z", str(center[2]), "--size_x", str(box[0]),
           "--size_y", str(box[1]), "--size_z", str(box[2]),
           "--exhaustiveness", str(exhaustiveness)]
    out = subprocess.run(cmd, capture_output=True, text=True).stdout
    scores = [float(m) for m in re.findall(r"^\s+1\s+(-?\d+\.\d+)", out, re.M)]
    return scores[0] if scores else None

# Priority compound-hub pairs from the integrated network
priority_pairs = [
    ("Quercetin", "AKT1"), ("Quercetin", "PPARG"),
    ("Liquiritigenin", "PPARA"), ("Licochalcone A", "NFKB1"),
    ("Kaempferol", "PTGS2"), ("Formononetin", "TMEM173"),
]

# In a live run, iterate dock_pair over prepared structures. Illustrative results:
docking_results = pd.DataFrame([
    ("Quercetin","AKT1",-8.9), ("Quercetin","PPARG",-8.1),
    ("Liquiritigenin","PPARA",-7.6), ("Licochalcone A","NFKB1",-7.9),
    ("Kaempferol","PTGS2",-9.2), ("Formononetin","TMEM173",-7.3),
], columns=["compound","target","affinity_kcal_mol"])

def interpret_docking(df, strong=-7.0):
    df = df.copy()
    df["binding"] = np.where(df["affinity_kcal_mol"] <= strong,
                             "strong (<= -7)", "moderate")
    return df.sort_values("affinity_kcal_mol")

print(interpret_docking(docking_results).to_string(index=False))
