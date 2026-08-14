# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.1 Step 1: Compound/Drug Selection > 1.3 Database Mining
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

"""
DrugBank for FDA-Approved Drugs
URL: https://go.drugbank.com/
"""

# Search and extract:
drugbank_info = {
    'Drug Card': {
        'Description': 'Mechanism, indication, pharmacodynamics',
        'Targets': 'Known protein targets with evidence',
        'Enzymes': 'Metabolizing enzymes (CYP450s)',
        'Transporters': 'Drug transporters (e.g., OATP, P-gp)',
        'Pharmacokinetics': 'Absorption, distribution, metabolism, excretion',
        'Clinical': 'Dosing, contraindications, interactions'
    },
    'Downloads': {
        'Free': 'Limited to web interface for non-commercial',
        'Paid': 'Full database download (academic license available)'
    }
}

# Example extraction for Metformin:
metformin_drugbank = {
    'DrugBank ID': 'DB00331',
    'Targets': [
        'AMP-activated protein kinase (AMPK)',
        'Mitochondrial complex I',
        'GPR40 (fatty acid receptor)',
        'Organic cation transporter 1 (OCT1)'
    ],
    'Indication': 'Type 2 diabetes mellitus',
    'Mechanism': 'Decreases hepatic glucose production, increases insulin sensitivity',
    'Pharmacokinetics': 'Oral bioavailability ~50-60%, not metabolized, excreted unchanged in urine'
}
