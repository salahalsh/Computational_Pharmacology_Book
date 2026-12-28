# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.5 Foundation Models for Multi-Omics Integration > 5.5.6 Applications in Precision Medicine > Patient-Specific Multi-Omics Networks
# Source file: section_5_5_foundation_models_multiomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def build_patient_network(patient_genomics, patient_transcriptomics, patient_proteomics, pipeline):
    """
    Build patient-specific multi-omics network.
    
    Args:
        patient_*: Patient-specific omics data
        pipeline: Trained MultiOmicsIntegrationPipeline
    
    Returns:
        Patient network, drug recommendations
    """
    # Generate patient embedding
    patient_data = {
        'genomics': patient_genomics,
        'rna': patient_transcriptomics,
        'protein': patient_proteomics
    }
    
    patient_emb = pipeline.integration_model.forward(**patient_data)
    
    # Compare to reference populations
    # Find most similar patients (for treatment matching)
    from sklearn.metrics.pairwise import cosine_similarity
    
    reference_embs = pipeline.generate_unified_embeddings()  # From reference cohort
    similarities = cosine_similarity(patient_emb.reshape(1, -1), reference_embs)
    
    most_similar_patients = np.argsort(similarities[0])[::-1][:10]
    
    # Recommend treatments based on similar patients
    recommended_treatments = []
    for similar_patient_idx in most_similar_patients:
        # Fetch treatment history of similar patient
        treatment = get_patient_treatment(similar_patient_idx)
        outcome = get_patient_outcome(similar_patient_idx)
        recommended_treatments.append((treatment, outcome, similarities[0][similar_patient_idx]))
    
    return recommended_treatments
