# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.2 Online Resources and MOOC Platforms > 20.2.2 Modeling Reach versus Completion
# Source file: chapter_20_section_2_online_resources_moocs.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def completers(enrolled, completion_rate):
    return int(round(enrolled * completion_rate))

settings = {
    "In-person classroom":        {"enrolled": 30,    "completion": 0.90},
    "MOOC (typical)":             {"enrolled": 50000, "completion": 0.08},
    "MOOC + engagement supports": {"enrolled": 50000, "completion": 0.15},  # reminders, deadlines, blended
}
print(f"{'Setting':30s} {'enrolled':>9} {'completion':>11} {'completers':>11}")
for name, s in settings.items():
    print(f"{name:30s} {s['enrolled']:>9,} {s['completion']:>10.0%} "
          f"{completers(s['enrolled'], s['completion']):>11,}")

classroom, mooc, mooc_sup = completers(30, 0.90), completers(50000, 0.08), completers(50000, 0.15)
print(f"\nMOOC trains {mooc/classroom:.0f}x more learners than one classroom despite low completion;")
print(f"engagement supports add a further {mooc_sup/mooc:.1f}x ({mooc:,} -> {mooc_sup:,}).")
