# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 14: Immunotherapy and Immune Networks
# Section: 14.3 CAR-T Cell Design Using Network Approaches > 14.3.4 Modeling CAR Logic Gates
# Source file: chapter_14_section_3_cart_cell_design_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

# Antigen profiles: only the tumor co-expresses A and B; normals carry one each.
cells = {
    "Tumor":     {"A": 1, "B": 1, "C": 0},
    "Normal_A":  {"A": 1, "B": 0, "C": 0},   # shares antigen A with the tumor
    "Normal_B":  {"A": 0, "B": 1, "C": 0},
    "Healthy_C": {"A": 0, "B": 0, "C": 1},    # carries a protected self-antigen
    "Normal_AB": {"A": 1, "B": 1, "C": 1},    # co-expresses BOTH targets and the
                                              # protected antigen. This is the only
                                              # cell on which the NOT arm changes a
                                              # decision, so without it the AND-NOT
                                              # column just repeats the AND column
                                              # and the brake is never exercised.
}

def car_decision(profile, logic):
    A, B, C = profile["A"], profile["B"], profile["C"]
    return {
        "single-CAR (A)":            bool(A),
        "OR (A or B)":               bool(A or B),
        "AND (A and B)":             bool(A and B),
        "AND-NOT (A and B, not C)":  bool((A and B) and not C),
    }[logic]

designs = ["single-CAR (A)", "OR (A or B)", "AND (A and B)", "AND-NOT (A and B, not C)"]
table = [{"cell": c, **{d: ("KILL" if car_decision(p, d) else "spare") for d in designs}}
         for c, p in cells.items()]
print(pd.DataFrame(table).to_string(index=False))

print("\nSpecificity check:")
for d in designs:
    kills_tumor = car_decision(cells["Tumor"], d)
    # Derived from `cells`, not hard-coded: a hard-coded list silently omits any
    # normal cell added later, and would report "harms normal tissue: False" for a
    # design the table above shows killing one.
    normals = [c for c in cells if c != "Tumor"]
    harms_normal = any(car_decision(cells[c], d) for c in normals)
    print(f"  {d:26s} kills tumor: {kills_tumor} | harms normal tissue: {harms_normal}")
