# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.2 Team Science and Collaborative Research Models > 19.2.2 Complementarity over Redundancy
# Source file: chapter_19_section_2_team_science_collaboration_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

required = {"network-modeling", "clinical", "statistics", "med-chemistry", "data-engineering", "regulatory"}

members = {
    "Comp-bio 1":   {"network-modeling", "statistics", "data-engineering"},
    "Comp-bio 2":   {"network-modeling", "data-engineering"},
    "Comp-bio 3":   {"network-modeling", "statistics"},
    "Clinician":    {"clinical", "regulatory"},
    "Statistician": {"statistics", "network-modeling"},
    "Med-chemist":  {"med-chemistry", "regulatory"},
}

def coverage(team):
    have = set().union(*(members[m] for m in team))
    return required & have, required - have          # covered, gaps

teams = {"Homogeneous (3 comp-bio)":     ["Comp-bio 1", "Comp-bio 2", "Comp-bio 3"],
         "Diverse (comp-bio+clin+chem)": ["Comp-bio 1", "Clinician", "Med-chemist"]}
for name, team in teams.items():
    covered, gaps = coverage(team)
    print(f"{name}: covers {len(covered)}/{len(required)}   gaps: {sorted(gaps) or 'none'}")
