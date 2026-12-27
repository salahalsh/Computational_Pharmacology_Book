# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 20: Educational Frameworks and Curriculum Development
# Section: 20.1 Teaching Network Pharmacology > 20.1.2 Sequencing the Curriculum as a Network
# Source file: chapter_20_section_1_teaching_network_pharmacology.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

prereq = nx.DiGraph()
prereq.add_edges_from([
    ("graph theory", "centrality"), ("centrality", "hubs & bottlenecks"),
    ("molecular biology", "protein interaction networks"),
    ("graph theory", "protein interaction networks"),
    ("protein interaction networks", "disease modules"),
    ("hubs & bottlenecks", "disease modules"),
    ("disease modules", "drug-target networks"), ("pharmacology", "drug-target networks"),
    ("drug-target networks", "network-based drug repurposing"),
    ("statistics", "network validation"),
    ("network-based drug repurposing", "clinical translation"),
    ("network validation", "clinical translation"),
])

print(f"Curriculum teachable (no circular prerequisites): {nx.is_directed_acyclic_graph(prereq)}")
print("\nRational teaching order (each concept after its prerequisites):")
for i, c in enumerate(nx.topological_sort(prereq), 1):
    needs = list(prereq.predecessors(c))
    print(f"  {i:2d}. {c:30s} (needs: {', '.join(needs) if needs else 'entry point'})")

roots = [n for n in prereq if prereq.in_degree(n) == 0]
caps  = [n for n in prereq if prereq.out_degree(n) == 0]
print(f"\nFoundations first: {roots}\nCapstone: {caps}")
