# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 2: Wrong Network Type Selection
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def select_network_type(research_question):
    """
    Recommend appropriate network type based on question
    """
    recommendations = []
    
    keywords = research_question.lower()
    
    if any(word in keywords for word in ['mechanism', 'target', 'drug']):
        recommendations.append({
            'Network_Type': 'Drug-Target-Disease',
            'Databases': ['DrugBank', 'STRING PPI', 'DisGeNET'],
            'Edge_Types': ['drug-target', 'PPI', 'gene-disease']
        })
    
    if 'pathway' in keywords or 'signaling' in keywords:
        recommendations.append({
            'Network_Type': 'Pathway-based',
            'Databases': ['KEGG', 'Reactome', 'WikiPathways'],
            'Edge_Types': ['pathway-gene', 'gene-pathway']
        })
    
    if 'expression' in keywords or 'correlation' in keywords:
        recommendations.append({
            'Network_Type': 'Co-expression',
            'Databases': ['GEO', 'Your RNA-seq data'],
            'Edge_Types': ['gene-gene correlation']
        })
    
    if 'regulatory' in keywords or 'transcription' in keywords:
        recommendations.append({
            'Network_Type': 'Gene Regulatory',
            'Databases': ['TRRUST', 'RegNetwork', 'ChIP-seq'],
            'Edge_Types': ['TF-target']
        })
    
    print(f"Research Question: {research_question}\n")
    print("RECOMMENDED NETWORK TYPES:")
    print("="*80)
    
    for i, rec in enumerate(recommendations, 1):
        print(f"\n{i}. {rec['Network_Type']}")
        print(f"   Databases: {', '.join(rec['Databases'])}")
        print(f"   Edge types: {', '.join(rec['Edge_Types'])}")
    
    return recommendations

# Example
question = "What is the molecular mechanism of compound X in treating disease Y?"
recs = select_network_type(question)
