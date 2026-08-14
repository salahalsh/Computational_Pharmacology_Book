# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.8 Practical Workflow: End-to-End Drug Repurposing with LLMs
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import anthropic
import networkx as nx
import pandas as pd

class DrugRepurposingPipeline:
    """
    Complete workflow:
    1. Mine literature for drug-disease associations
    2. Build knowledge graph
    3. Generate repurposing hypotheses
    4. Evaluate with LLM + literature evidence
    5. Prioritize candidates
    """
    
    def __init__(self, llm_client):
        self.llm = llm_client
        self.kg_builder = KnowledgeGraphBuilder()
        self.evaluator = HypothesisEvaluator(llm_client)
    
    def run_pipeline(self, disease, candidate_drugs, literature_query):
        """
        Args:
            disease: Target disease (e.g., "Alzheimer's disease")
            candidate_drugs: List of drugs to screen
            literature_query: PubMed query for background knowledge
        
        Returns:
            DataFrame of prioritized drug candidates
        """
        print(f"Step 1: Mining literature for {disease}...")
        abstracts = fetch_pubmed_abstracts(literature_query, max_results=500)
        self.kg_builder.process_corpus(abstracts)
        
        print(f"Step 2: Extracting drug-disease paths from knowledge graph...")
        drug_scores = []
        
        for drug in candidate_drugs:
            # Find paths in knowledge graph
            paths = self.kg_builder.query_paths(drug, disease, max_length=3)
            
            # Evaluate hypothesis with LLM
            result = self.evaluator.evaluate_hypothesis(
                disease=disease,
                gene="",
                drug=drug
            )
            
            drug_scores.append({
                "drug": drug,
                "llm_score": result['score'],
                "kg_path_count": len(paths),
                "evidence_pmids": len(result['evidence']),
                "justification": result['justification']
            })
        
        print(f"Step 3: Prioritizing candidates...")
        df = pd.DataFrame(drug_scores)
        
        # Composite score: LLM + KG paths + evidence count
        df['composite_score'] = (
            0.5 * df['llm_score'] / 10 +  # Normalize to 0-1
            0.3 * df['kg_path_count'] / df['kg_path_count'].max() +
            0.2 * df['evidence_pmids'] / df['evidence_pmids'].max()
        )
        
        df = df.sort_values('composite_score', ascending=False)
        
        return df
    
    def generate_report(self, results_df, top_n=10):
        """Generate natural language report for top candidates"""
        top_candidates = results_df.head(top_n)
        
        candidate_summaries = []
        for idx, row in top_candidates.iterrows():
            summary = f"{row['drug']}: Composite score {row['composite_score']:.2f}. {row['justification']}"
            candidate_summaries.append(summary)
        
        prompt = f"""
Generate a concise executive summary for the following drug repurposing candidates:

{chr(10).join(candidate_summaries)}

Structure your summary with:
1. Overview (1 paragraph)
2. Top 3 most promising candidates with brief rationale
3. Recommended next steps (experimental validation, clinical trial design)
"""
        
        message = self.llm.messages.create(
            model="claude-3-5-sonnet-20241022",
            max_tokens=1024,
            messages=[{"role": "user", "content": prompt}]
        )
        
        return message.content[0].text

# Example: Drug repurposing for Alzheimer's disease
llm_client = anthropic.Anthropic(api_key="your-api-key")
pipeline = DrugRepurposingPipeline(llm_client)

fda_approved_drugs = [
    "Metformin", "Losartan", "Sildenafil", "Pioglitazone", 
    "Atorvastatin", "Ibuprofen", "Celecoxib", "Aspirin"
]

results = pipeline.run_pipeline(
    disease="Alzheimer's disease",
    candidate_drugs=fda_approved_drugs,
    literature_query="Alzheimer's disease AND neurodegeneration AND drug"
)

# Generate report
report = pipeline.generate_report(results, top_n=5)

print("="*80)
print("DRUG REPURPOSING REPORT: Alzheimer's Disease")
print("="*80)
print(report)

# Export results
results.to_csv("alzheimers_repurposing_candidates.csv", index=False)
