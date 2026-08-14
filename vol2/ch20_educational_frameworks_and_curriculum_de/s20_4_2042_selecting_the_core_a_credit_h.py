# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.4 Integration into Pharmacy and Medical Curricula > 20.4.2 Selecting the Core: A Credit-Hour Budget
# Source file: chapter_20_section_4_curriculum_integration.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from itertools import combinations

# (competency, educational value 1-10, credit-hours to teach well)
comp = [
    ("network thinking / concepts",            9, 3),
    ("reading & interpreting network figures", 7, 2),
    ("interpreting drug-target networks",      9, 4),
    ("using a network tool (hands-on)",        8, 4),
    ("building a network from data",           6, 8),
    ("advanced graph algorithms",              5, 10),
    ("network validation basics",              6, 6),
]
BUDGET = 12   # credit-hours available for an integrated module

best = (0, ())
for r in range(len(comp) + 1):
    for sub in combinations(comp, r):
        if sum(c[2] for c in sub) <= BUDGET and sum(c[1] for c in sub) > best[0]:
            best = (sum(c[1] for c in sub), sub)

max_value, full_hours = sum(c[1] for c in comp), sum(c[2] for c in comp)
print(f"Teaching everything needs {full_hours} h (infeasible in a {BUDGET}-h slot).")
print(f"Optimal {BUDGET}-h module: {best[0]}/{max_value} value ({best[0]/max_value:.0%}) "
      f"in {sum(c[2] for c in best[1])} h:")
for c in best[1]:
    print(f"   - {c[0]:38s} (value {c[1]}, {c[2]} h)")
