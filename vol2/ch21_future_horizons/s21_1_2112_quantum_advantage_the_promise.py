# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 21: Future Horizons
# Section: 21.1 Quantum Computing for Network Analysis > 21.1.2 Quantum Advantage: The Promise
# Source file: chapter_21_section_1_quantum_computing.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

OPS_PER_SEC = 1e12          # optimistic operation rate

def years(ops):
    return ops / OPS_PER_SEC / (60*60*24*365)

print(f"{'n':>4} {'classical 2^n':>15} {'quantum 2^(n/2)':>16} {'classical yrs':>14} {'quantum yrs':>12}")
for n in [30, 50, 70, 90]:
    c_ops, q_ops = 2.0**n, 2.0**(n/2)          # brute force vs Grover-style quadratic speedup
    print(f"{n:>4} {c_ops:>15.2e} {q_ops:>16.2e} {years(c_ops):>14.2e} {years(q_ops):>12.2e}")

n = 70
print(f"\nAt n={n}: quantum uses ~{2.0**n/2.0**(n/2):.1e}x fewer operations "
      f"({years(2.0**n):.0f} classical years -> under a second quantum) -- IN PRINCIPLE.")
