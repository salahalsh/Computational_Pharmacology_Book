# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.10.1 Version Control for Analysis Scripts > Branching for Safe Experimentation
# Source file: chapter_10_section_10_reproducible_research.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Create branch for new feature
git checkout -b feature/add-pathway-enrichment

# Work on new analysis
cat > scripts/pathway_enrichment.py << 'EOF'
"""
Pathway Enrichment Analysis
Uses KEGG pathways for network interpretation
"""
import gseapy as gp

def run_pathway_enrichment(gene_list, organism='human'):
    """Run KEGG pathway enrichment"""
    enr = gp.enrichr(
        gene_list=gene_list,
        gene_sets='KEGG_2021_Human',
        organism=organism,
        outdir='results/enrichment'
    )
    return enr.results
EOF

git add scripts/pathway_enrichment.py
git commit -m "Add KEGG pathway enrichment analysis"

# Test the new feature...
# If it works, merge to main
git checkout main
git merge feature/add-pathway-enrichment

# If it doesn't work, abandon branch
git checkout main
git branch -D feature/add-pathway-enrichment
