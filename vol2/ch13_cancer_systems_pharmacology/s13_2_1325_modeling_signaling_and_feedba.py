# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 13: Cancer Systems Pharmacology
# Section: 13.2 Oncogenic Signaling Pathway Networks > 13.2.5 Modeling Signaling and Feedback
# Source file: chapter_13_section_2_oncogenic_signaling_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def simulate(d_mek=1.0, d_rtk=1.0, ext=1.0, k_fb=2.0, alpha=0.2, steps=400):
    """MAPK signal-flux cascade with an ERK -| RTK negative-feedback edge.
    d_mek, d_rtk: drug factors in [0,1] (1.0 = no drug, 0.0 = full block).
    alpha: relaxation factor that damps the feedback loop to a steady state."""
    a = {"RTK": 0.3, "RAS": 0.3, "RAF": 0.3, "MEK": 0.3, "ERK": 0.3}
    for _ in range(steps):
        # ERK suppresses RTK (negative feedback); an RTK inhibitor blocks RTK directly
        RTK = max(ext * (1.0 - k_fb * a["ERK"]), 0.0) * d_rtk
        target = {"RTK": RTK,
                  "RAS": a["RTK"],
                  "RAF": a["RAS"],
                  "MEK": a["RAF"] * d_mek,      # a MEK inhibitor lowers MEK output
                  "ERK": a["MEK"]}
        for n in a:
            a[n] = (1 - alpha) * a[n] + alpha * target[n]   # damped update
    return a

base  = simulate()                              # untreated
mono  = simulate(d_mek=0.3)                      # MEK inhibitor alone
combo = simulate(d_mek=0.3, d_rtk=0.2)           # MEK inhibitor + RTK inhibitor

def supp(x):  # % ERK suppression vs baseline
    return 100 * (1 - x["ERK"] / base["ERK"])

print(f"baseline    ERK={base['ERK']:.3f}  RTK={base['RTK']:.3f}")
print(f"MEKi alone  ERK={mono['ERK']:.3f}  RTK={mono['RTK']:.3f}  "
      f"({supp(mono):.0f}% suppression)")
print(f"MEKi + RTKi ERK={combo['ERK']:.3f}  RTK={combo['RTK']:.3f}  "
      f"({supp(combo):.0f}% suppression)")
