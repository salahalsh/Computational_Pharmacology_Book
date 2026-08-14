# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.3 Relation Extraction from Biomedical Text > Approach 1: Supervised Relation Extraction
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from transformers import AutoTokenizer, AutoModelForSequenceClassification
import torch

# Load pre-trained model for relation extraction
model_name = "allenai/biomed-roberta-base"
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModelForSequenceClassification.from_pretrained(model_name, num_labels=3)  # INHIBITS, ACTIVATES, NO_RELATION

def extract_relation(text, entity1, entity2):
    """
    Extract relation between two entities in text.
    
    Args:
        text: Sentence or paragraph
        entity1: First entity (e.g., "aspirin")
        entity2: Second entity (e.g., "COX-2")
    
    Returns:
        Predicted relation type
    """
    # Mark entities with special tokens
    marked_text = text.replace(entity1, f"[E1]{entity1}[/E1]")
    marked_text = marked_text.replace(entity2, f"[E2]{entity2}[/E2]")
    
    # Tokenize and predict
    inputs = tokenizer(marked_text, return_tensors="pt", truncation=True, max_length=512)
    with torch.no_grad():
        outputs = model(**inputs)
        logits = outputs.logits
        predicted_class = torch.argmax(logits, dim=1).item()
    
    relation_types = ["INHIBITS", "ACTIVATES", "NO_RELATION"]
    return relation_types[predicted_class]

# Example usage
text = "Aspirin is a nonsteroidal anti-inflammatory drug that inhibits COX-2 enzyme activity."
relation = extract_relation(text, "Aspirin", "COX-2")
print(f"Relation: Aspirin {relation} COX-2")  # Output: Aspirin INHIBITS COX-2
