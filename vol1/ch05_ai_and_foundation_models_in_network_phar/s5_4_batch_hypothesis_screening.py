# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.5 Hypothesis Generation and Evaluation > Batch Hypothesis Screening
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def batch_hypothesis_screening(drug_list, disease_list, evaluator):
    """
    Screen multiple drug-disease combinations.
    
    Args:
        drug_list: List of drugs
        disease_list: List of diseases
        evaluator: HypothesisEvaluator instance
    
    Returns:
        DataFrame with scores for all combinations
    """
    import pandas as pd
    from tqdm import tqdm
    
    results = []
    
    total = len(drug_list) * len(disease_list)
    with tqdm(total=total) as pbar:
        for drug in drug_list:
            for disease in disease_list:
                try:
                    result = evaluator.evaluate_hypothesis(
                        disease=disease,
                        gene="",  # Leave blank for drug-disease only
                        drug=drug
                    )
                    results.append({
                        "drug": drug,
                        "disease": disease,
                        "score": result['score'],
                        "evidence_count": len(result['evidence'])
                    })
                except Exception as e:
                    print(f"Error evaluating {drug}-{disease}: {e}")
                
                pbar.update(1)
    
    df = pd.DataFrame(results)
    df = df.sort_values("score", ascending=False)
    
    return df

# Screen FDA-approved drugs for Alzheimer's disease
fda_drugs = ["Metformin", "Losartan", "Atorvastatin", "Sildenafil", ...]
diseases = ["Alzheimer's disease"]

screening_results = batch_hypothesis_screening(fda_drugs, diseases, evaluator)

# Top candidates
print("Top 10 repurposing candidates:")
print(screening_results.head(10))
