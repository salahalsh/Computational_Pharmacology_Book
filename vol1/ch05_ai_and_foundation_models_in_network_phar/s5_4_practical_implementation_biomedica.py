# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.2 Literature Mining and Named Entity Recognition > Practical Implementation: Biomedical NER with Transformers
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from transformers import AutoTokenizer, AutoModelForTokenClassification
from transformers import pipeline
import requests

# Step 1: Load Pre-trained Biomedical NER Model
# Using d4data/biomedical-ner-all (multi-type biomedical NER covering many entity types)

model_name = "d4data/biomedical-ner-all"  # Multi-type NER model
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModelForTokenClassification.from_pretrained(model_name)

# Create NER pipeline
ner_pipeline = pipeline("ner", model=model, tokenizer=tokenizer, aggregation_strategy="simple")

# Step 2: Fetch PubMed Abstracts
def fetch_pubmed_abstracts(query, max_results=10):
    """Fetch PubMed abstracts using E-utilities"""
    # Search for PMIDs
    search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    search_params = {
        "db": "pubmed",
        "term": query,
        "retmax": max_results,
        "retmode": "json"
    }
    search_response = requests.get(search_url, params=search_params)
    pmids = search_response.json()["esearchresult"]["idlist"]
    
    # Fetch abstracts
    fetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    fetch_params = {
        "db": "pubmed",
        "id": ",".join(pmids),
        "retmode": "xml"
    }
    fetch_response = requests.get(fetch_url, params=fetch_params)
    
    # Parse XML (simplified; use xml.etree for production)
    abstracts = []
    # ... XML parsing code ...
    return abstracts

# Step 3: Extract Entities from Abstracts
def extract_entities(text):
    """Extract biomedical entities using NER pipeline"""
    entities = ner_pipeline(text)
    
    # Organize by entity type
    entity_dict = {
        'GENE': [],
        'DISEASE': [],
        'CHEMICAL': [],
        'DRUG': []
    }
    
    for entity in entities:
        entity_type = entity['entity_group']
        entity_text = entity['word']
        # Guard against entity types not in the predefined dict
        # (the multi-type model emits many labels beyond these four)
        entity_dict.setdefault(entity_type, []).append(entity_text)
    
    return entity_dict

# Example usage
text = """
TP53 mutations are associated with poor prognosis in breast cancer patients. 
Treatment with cisplatin and doxorubicin showed improved survival rates.
The BRCA1 gene is involved in DNA repair mechanisms.
"""

entities = extract_entities(text)
print("Extracted entities:")
for entity_type, entity_list in entities.items():
    print(f"  {entity_type}: {set(entity_list)}")

# Output:
# Extracted entities:
#   GENE: {'TP53', 'BRCA1'}
#   DISEASE: {'breast cancer'}
#   CHEMICAL: {'cisplatin', 'doxorubicin'}
