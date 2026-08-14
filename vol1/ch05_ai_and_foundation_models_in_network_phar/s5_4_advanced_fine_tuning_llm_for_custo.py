# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.2 Literature Mining and Named Entity Recognition > Advanced: Fine-Tuning LLM for Custom Entity Types
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from transformers import AutoTokenizer, AutoModelForTokenClassification, TrainingArguments, Trainer
from datasets import Dataset
import torch

# Step 1: Prepare Training Data
# Format: List of (text, entities) tuples
# Entities: [(start, end, label), ...]

training_data = [
    {
        "text": "The MAPK pathway is activated by EGF receptor.",
        "entities": [(4, 8, "PATHWAY"), (29, 32, "PROTEIN")]
    },
    {
        "text": "HeLa cells were treated with 10 μM rapamycin for 24 hours.",
        "entities": [(0, 4, "CELL_LINE"), (39, 49, "DRUG")]
    },
    # ... more examples ...
]

# Convert to token-level labels
def tokenize_and_align_labels(examples):
    """Convert character-level entity spans to token-level labels"""
    tokenizer = AutoTokenizer.from_pretrained("dmis-lab/biobert-base-cased-v1.1")
    
    tokenized_inputs = tokenizer(examples["text"], truncation=True, padding=True)
    
    labels = []
    for i, text in enumerate(examples["text"]):
        word_ids = tokenized_inputs.word_ids(batch_index=i)
        label_ids = [-100] * len(word_ids)  # -100 = ignore in loss
        
        # Map entity spans to token indices
        for start, end, entity_type in examples["entities"][i]:
            # Find tokens corresponding to character span
            # ... mapping logic ...
            pass
        
        labels.append(label_ids)
    
    tokenized_inputs["labels"] = labels
    return tokenized_inputs

# Step 2: Fine-Tune Model
model_name = "dmis-lab/biobert-base-cased-v1.1"
model = AutoModelForTokenClassification.from_pretrained(model_name, num_labels=len(label_list))

training_args = TrainingArguments(
    output_dir="./results",
    learning_rate=2e-5,
    per_device_train_batch_size=16,
    num_train_epochs=3,
    weight_decay=0.01,
)

trainer = Trainer(
    model=model,
    args=training_args,
    train_dataset=train_dataset,
    eval_dataset=eval_dataset,
)

trainer.train()
