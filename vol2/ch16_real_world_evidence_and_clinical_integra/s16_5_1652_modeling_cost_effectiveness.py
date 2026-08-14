# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.5 Health Economics and Implementation Science > 16.5.2 Modeling Cost-Effectiveness
# Source file: chapter_16_section_5_health_economics_implementation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

p_risk    = 0.12     # prevalence of the high-risk profile (variant / high-risk module)
c_test    = 100      # cost of the network/PGx test
c_drug    = 500      # standard drug course
c_alt     = 650      # safer alternative
c_ade     = 20000    # cost of managing a serious adverse drug event
q_healthy, q_ade = 1.00, 0.70                              # QALYs with / without an ADE
ade = {"low": 0.02, "high": 0.30, "alt": 0.03}             # ADE risk by group

def treat_all():                                            # standard drug for everyone
    p = p_risk*ade["high"] + (1-p_risk)*ade["low"]
    return c_drug + p*c_ade, q_healthy - p*(q_healthy-q_ade)

def guided():                                               # test, switch high-risk to alternative
    cost_lo = c_drug + ade["low"]*c_ade; q_lo = q_healthy - ade["low"]*(q_healthy-q_ade)
    cost_hi = c_alt  + ade["alt"]*c_ade; q_hi = q_healthy - ade["alt"]*(q_healthy-q_ade)
    cost = c_test + (1-p_risk)*cost_lo + p_risk*cost_hi
    qaly = (1-p_risk)*q_lo + p_risk*q_hi
    return cost, qaly

ca, qa = treat_all(); cg, qg = guided()
dcost, dqaly = cg - ca, qg - qa
print(f"Treat-all: cost=${ca:.0f}  QALY={qa:.4f}")
print(f"Guided   : cost=${cg:.0f}  QALY={qg:.4f}")
if dcost < 0 and dqaly > 0:
    print(f"Guided DOMINATES: saves ${-dcost:.0f} and gains {dqaly:.4f} QALY per patient.")
else:
    print(f"ICER = ${dcost/dqaly:,.0f} per QALY")
wtp = 50000
print(f"Net monetary benefit (WTP ${wtp:,}/QALY): "
      f"treat-all ${qa*wtp-ca:,.0f} vs guided ${qg*wtp-cg:,.0f}")
