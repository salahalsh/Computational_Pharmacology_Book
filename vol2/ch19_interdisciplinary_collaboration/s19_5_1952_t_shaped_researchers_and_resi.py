# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 19: Interdisciplinary Collaboration
# Section: 19.5 Training the Next Generation > 19.5.2 T-Shaped Researchers and Resilience
# Source file: chapter_19_section_5_training_next_generation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

required = {"A", "B", "C", "D"}      # four required competencies

specialists = {"S1": {"A"}, "S2": {"B"}, "S3": {"C"}, "S4": {"D"}}          # narrow (I-shaped)
t_shaped    = {"T1": {"A", "B"}, "T2": {"B", "C"}, "T3": {"C", "D"}, "T4": {"D", "A"}}  # deep + broad

def covered(team, members):
    return len(required & set().union(*(members[m] for m in team)))

def resilience(members):
    team = list(members)
    full  = covered(team, members)
    worst = min(covered([m for m in team if m != drop], members) for drop in team)
    return full, worst

for name, members in [("Specialist team (I-shaped)", specialists), ("T-shaped team", t_shaped)]:
    full, worst = resilience(members)
    tag = "RESILIENT" if worst == len(required) else "GAP appears"
    print(f"{name}: full {full}/4, worst after one member leaves {worst}/4  ({tag})")
