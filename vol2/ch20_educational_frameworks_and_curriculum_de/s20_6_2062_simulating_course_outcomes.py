# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.6 Case Study: Designing a Network-Pharmacology Course > 20.6.2 Simulating Course Outcomes
# Source file: chapter_20_section_6_case_study_course_design.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
rng = np.random.default_rng(0)
N, MODULES = 5000, 7

def run_course(sequenced, active):
    passed_all = 0
    p_base = 0.90 if active else 0.65                 # active/hands-on delivery raises pass rate
    for _ in range(N):
        prereq_ok, ok = True, True
        for m in range(MODULES):
            p = p_base - (0.25 if (not sequenced and not prereq_ok) else 0.0)  # unmet prereqs hurt
            passed = rng.random() < p
            prereq_ok = passed if sequenced else (rng.random() < 0.6)
            if not passed:
                ok = False; break
        passed_all += ok
    return passed_all / N

designs = {
    "Poor (unsequenced, passive)":   run_course(False, False),
    "Sequenced only":                run_course(True,  False),
    "Active only":                   run_course(False, True),
    "Well designed (both)":          run_course(True,  True),
}
for name, frac in designs.items():
    print(f"   {name:30s} {frac:.0%} master the full course")
print(f"Good design: {designs['Well designed (both)']/designs['Poor (unsequenced, passive)']:.0f}x more competent graduates")
