# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.5 Hypothesis Generation and Evaluation > Modern Approach: LLM-Powered Hypothesis Evaluation
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

class HypothesisEvaluator:
    """
    Evaluate biomedical hypotheses using retrieval-augmented generation (RAG).
    Combines literature-based discovery with LLM reasoning.
    """
    
    def __init__(self, llm_client):
        self.llm = llm_client
        self.relevance_threshold = 0.7
    
    def evaluate_hypothesis(self, disease, gene, drug, max_abstracts=20):
        """
        Evaluate hypothesis: "Does DRUG affect GENE in DISEASE context?"
        
        Returns:
            score: Hypothesis support score (0-10)
            justification: Natural language explanation
            evidence: List of relevant PMIDs
        """
        # Step 1: Retrieve relevant abstracts
        query = f"{disease} AND {gene} AND {drug}"
        abstracts = self._fetch_abstracts(query, max_abstracts)
        
        # Step 2: Filter for relevance
        relevant_abstracts = []
        for abstract in abstracts:
            relevance = self._compute_relevance(abstract, disease, gene, drug)
            if relevance > self.relevance_threshold:
                relevant_abstracts.append(abstract)
        
        # Step 3: LLM evaluation
        hypothesis = f"{drug} modulates {gene} expression/activity in {disease}"
        score, justification = self._llm_evaluate(hypothesis, relevant_abstracts)
        
        evidence_pmids = [ab['pmid'] for ab in relevant_abstracts]
        
        return {
            "hypothesis": hypothesis,
            "score": score,
            "justification": justification,
            "evidence": evidence_pmids,
            "num_abstracts_analyzed": len(relevant_abstracts)
        }
    
    def _fetch_abstracts(self, query, max_results):
        """Fetch PubMed abstracts (implementation from earlier)"""
        # ... E-utilities API call ...
        pass
    
    def _compute_relevance(self, abstract, disease, gene, drug):
        """
        Compute relevance score using fine-tuned classifier or LLM.
        
        Returns: Relevance score (0-1)
        """
        text = f"{abstract['title']} {abstract['abstract']}"
        
        # Simple heuristic (replace with fine-tuned model in production)
        mentions_disease = disease.lower() in text.lower()
        mentions_gene = gene.upper() in text.upper()
        mentions_drug = drug.lower() in text.lower()
        
        # Count mentions
        score = (
            0.4 * mentions_disease +
            0.3 * mentions_gene +
            0.3 * mentions_drug
        )
        
        return score
    
    def _llm_evaluate(self, hypothesis, abstracts):
        """
        Use LLM to evaluate hypothesis given evidence.
        
        Returns:
            score: 0-10 (support for hypothesis)
            justification: Natural language explanation
        """
        # Construct prompt with abstracts as context
        context = "\n\n".join([
            f"[PMID {ab['pmid']}] {ab['title']}\n{ab['abstract'][:500]}..."
            for ab in abstracts[:10]  # Limit to avoid context overflow
        ])
        
        prompt = f"""
You are a biomedical expert evaluating scientific hypotheses based on published literature.

Hypothesis: {hypothesis}

Relevant literature:
{context}

Task:
1. Evaluate the hypothesis on a scale of 0-10:
   - 0-3: Not supported (contradicted or no evidence)
   - 4-6: Weakly supported (some indirect evidence)
   - 7-10: Strongly supported (direct evidence)

2. Provide a concise justification (2-3 sentences) citing specific findings from the abstracts.

Format your response as:
Score: [0-10]
Justification: [Your explanation]
"""
        
        message = self.llm.messages.create(
            model="claude-3-5-sonnet-20241022",
            max_tokens=512,
            messages=[{"role": "user", "content": prompt}]
        )
        
        response = message.content[0].text
        
        # Parse score and justification
        lines = response.strip().split('\n')
        score = int(lines[0].split(':')[1].strip())
        justification = lines[1].split(':', 1)[1].strip()
        
        return score, justification

# Example Usage
import anthropic

llm_client = anthropic.Anthropic(api_key="your-api-key")
evaluator = HypothesisEvaluator(llm_client)

# Evaluate drug repurposing hypothesis
result = evaluator.evaluate_hypothesis(
    disease="Alzheimer's disease",
    gene="APP",
    drug="Metformin"
)

print(f"Hypothesis: {result['hypothesis']}")
print(f"Support Score: {result['score']}/10")
print(f"Justification: {result['justification']}")
print(f"Evidence: {len(result['evidence'])} PMIDs")
