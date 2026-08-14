# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.4 Knowledge Graph Construction > Advanced: LLM-Enhanced Knowledge Graph Completion
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def complete_knowledge_graph_with_llm(kg, entity1, entity2):
    """
    Predict potential relation between two entities using LLM reasoning.
    
    Args:
        kg: KnowledgeGraphBuilder instance
        entity1, entity2: Entities to check for potential relation
    
    Returns:
        Predicted relation and confidence
    """
    # Get context: neighbors of both entities
    neighbors1 = list(kg.graph.neighbors(entity1))[:5]
    neighbors2 = list(kg.graph.neighbors(entity2))[:5]
    
    prompt = f"""
Given the following biomedical knowledge:

Entity 1: {entity1}
Known interactions: {', '.join(neighbors1)}

Entity 2: {entity2}
Known interactions: {', '.join(neighbors2)}

Question: Is there a plausible biological relationship between {entity1} and {entity2}?
If yes, what is the most likely relationship type (INHIBITS, ACTIVATES, BINDS, TREATS, REGULATES)?
If no clear relationship exists, respond with NO_RELATION.

Provide your reasoning and confidence score (0-1).
"""
    
    # Call LLM
    client = anthropic.Anthropic(api_key="your-api-key")
    message = client.messages.create(
        model="claude-3-5-sonnet-20241022",
        max_tokens=512,
        messages=[{"role": "user", "content": prompt}]
    )
    
    response = message.content[0].text
    
    # Parse response
    # ... extract relation type and confidence ...
    
    return predicted_relation, confidence

# Use for drug repurposing
drug = "Metformin"
disease = "Alzheimer's disease"
relation, confidence = complete_knowledge_graph_with_llm(builder, drug, disease)

if confidence > 0.7:
    print(f"Potential repurposing: {drug} may {relation} {disease} (confidence: {confidence:.2f})")
