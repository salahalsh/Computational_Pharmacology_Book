# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 16: Real-World Evidence and Clinical Integration
# Section: 16.3 Drug-Drug Interaction and Polypharmacy Networks > 16.3.4 Modeling a Patient's Interaction Burden
# Source file: chapter_16_section_3_drug_interaction_polypharmacy_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

# Drug-drug interaction network: edges weighted by interaction severity (1-3)
ddi = nx.Graph()
edges = [
    ("Warfarin","Amiodarone",3), ("Warfarin","Aspirin",3), ("Warfarin","Fluconazole",3),
    ("Warfarin","Simvastatin",1), ("Amiodarone","Simvastatin",3), ("Amiodarone","Digoxin",3),
    ("Simvastatin","Clarithromycin",3), ("Clarithromycin","Digoxin",2), ("Aspirin","Ibuprofen",2),
    ("Digoxin","Furosemide",2), ("Furosemide","Lisinopril",1), ("Lisinopril","Spironolactone",2),
    ("Metformin","Lisinopril",1), ("Sertraline","Warfarin",2), ("Sertraline","Ibuprofen",2),
]
for a, b, w in edges:
    ddi.add_edge(a, b, severity=w)

def burden(regimen):                              # total interaction severity among drugs taken
    sub = ddi.subgraph(regimen)
    return sum(d["severity"] for *_, d in sub.edges(data=True))

def keystone(regimen):                            # drug whose removal cuts the burden most
    base = burden(regimen)
    drops = {d: base - burden([x for x in regimen if x != d]) for d in regimen}
    return max(drops, key=drops.get), drops

patient = ["Warfarin","Amiodarone","Simvastatin","Aspirin","Digoxin","Metformin","Lisinopril"]
b = burden(patient)
k, drops = keystone(patient)
print(f"Interaction burden of {len(patient)}-drug regimen: {b}")
print(f"Keystone drug to deprescribe: {k} (cuts burden by {drops[k]} -> {b - drops[k]})")
print("Burden cut if each drug removed:", dict(sorted(drops.items(), key=lambda kv: -kv[1])))
