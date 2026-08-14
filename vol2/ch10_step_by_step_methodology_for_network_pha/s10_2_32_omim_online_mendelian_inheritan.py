# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.3 Step 3: Disease Target Collection > 3.2 OMIM (Online Mendelian Inheritance in Man)
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

alzheimers_omim = {
    'disease': 'Alzheimer Disease (AD)',
    'omim_id': '104300',
    'genes': [
        {'gene': 'APP', 'location': '21q21.3', 'mutations': 25, 'inheritance': 'Autosomal dominant'},
        {'gene': 'PSEN1', 'location': '14q24.2', 'mutations': 185, 'inheritance': 'Autosomal dominant'},
        {'gene': 'PSEN2', 'location': '1q42.13', 'mutations': 14, 'inheritance': 'Autosomal dominant'},
        {'gene': 'APOE', 'location': '19q13.32', 'mutations': 'ε4 risk allele', 'inheritance': 'Complex'}
    ]
}
