# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.3 Relation Extraction from Biomedical Text > Approach 2: LLM-Based Relation Extraction with Few-Shot Learning
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import anthropic  # Claude API
import openai     # GPT-4 API

def extract_relations_with_llm(text, entity_pairs):
    """
    Extract relations using LLM with few-shot prompting.
    
    Args:
        text: Abstract or full text
        entity_pairs: List of (entity1, entity2) tuples
    
    Returns:
        Dict of {(entity1, entity2): relation}
    """
    # Construct few-shot prompt
    prompt = f"""
Extract biomedical relationships from the following text. For each entity pair, identify the relationship type.

Relationship types:
- INHIBITS: Entity 1 inhibits entity 2
- ACTIVATES: Entity 1 activates entity 2
- BINDS: Entity 1 binds to entity 2
- TREATS: Entity 1 (drug) treats entity 2 (disease)
- CAUSES: Entity 1 causes entity 2
- REGULATES: Entity 1 regulates entity 2
- NO_RELATION: No clear relationship

Examples:
Text: "Metformin reduces blood glucose by inhibiting hepatic gluconeogenesis."
Entity pair: (Metformin, gluconeogenesis)
Relation: INHIBITS

Text: "Insulin activates the PI3K/AKT signaling pathway."
Entity pair: (Insulin, PI3K/AKT pathway)
Relation: ACTIVATES

Now extract relations from:
Text: {text}

Entity pairs to analyze:
{chr(10).join([f"- ({e1}, {e2})" for e1, e2 in entity_pairs])}

For each pair, output: (Entity1, Entity2) -> RELATION_TYPE
"""
    
    # Call LLM (Claude or GPT-4)
    client = anthropic.Anthropic(api_key="your-api-key")
    message = client.messages.create(
        model="claude-3-5-sonnet-20241022",
        max_tokens=1024,
        messages=[{"role": "user", "content": prompt}]
    )
    
    response_text = message.content[0].text
    
    # Parse response
    relations = {}
    for line in response_text.strip().split('\n'):
        if '->' in line:
            # Parse: (Entity1, Entity2) -> RELATION_TYPE
            pair_str, relation = line.split('->')
            # ... parsing logic ...
            pass
    
    return relations

# Example
text = """
TP53 mutations are commonly found in human cancers. The p53 protein regulates cell cycle arrest 
and apoptosis. Nutlin-3 is a small molecule that binds to MDM2, preventing MDM2-mediated 
degradation of p53. This leads to p53 activation and tumor growth inhibition.
"""

entity_pairs = [
    ("TP53", "cancer"),
    ("p53", "cell cycle arrest"),
    ("Nutlin-3", "MDM2"),
    ("p53", "MDM2"),
    ("Nutlin-3", "tumor growth")
]

relations = extract_relations_with_llm(text, entity_pairs)
