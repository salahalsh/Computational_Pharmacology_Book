# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.6 Automated Network Annotation > Task: Enrich Biological Networks with Functional Information
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

class NetworkAnnotator:
    """Automatically annotate biological networks using LLM"""
    
    def __init__(self, llm_client):
        self.llm = llm_client
    
    def annotate_protein(self, protein_name, ppi_network):
        """
        Generate functional annotation for protein based on network context.
        
        Args:
            protein_name: Protein to annotate
            ppi_network: NetworkX graph of protein-protein interactions
        
        Returns:
            Annotation dict with function, pathways, GO terms
        """
        # Get network context
        neighbors = list(ppi_network.neighbors(protein_name))[:10]
        
        # Fetch known information from UniProt/databases (optional)
        uniprot_info = self._fetch_uniprot_info(protein_name)
        
        # LLM-based annotation
        prompt = f"""
Protein: {protein_name}

Network context:
Interacting partners: {', '.join(neighbors)}

Known information:
{uniprot_info}

Task: Provide a comprehensive functional annotation for this protein:
1. Biological function (2-3 sentences)
2. Cellular processes involved
3. Key pathways
4. Clinical relevance (if any)

Format your response as structured JSON:
{{
  "function": "...",
  "processes": ["...", "..."],
  "pathways": ["...", "..."],
  "clinical_relevance": "..."
}}
"""
        
        message = self.llm.messages.create(
            model="claude-3-5-sonnet-20241022",
            max_tokens=1024,
            messages=[{"role": "user", "content": prompt}]
        )
        
        # Parse JSON response
        import json
        annotation = json.loads(message.content[0].text)
        
        return annotation
    
    def annotate_network(self, network, node_list=None):
        """
        Annotate all nodes in network (or subset).
        
        Args:
            network: NetworkX graph
            node_list: Optional list of nodes to annotate (default: all)
        
        Returns:
            Dict of {node: annotation}
        """
        if node_list is None:
            node_list = list(network.nodes())
        
        annotations = {}
        for node in node_list:
            try:
                annotation = self.annotate_protein(node, network)
                annotations[node] = annotation
                
                # Add annotation to network
                network.nodes[node]['annotation'] = annotation
            except Exception as e:
                print(f"Failed to annotate {node}: {e}")
        
        return annotations
    
    def _fetch_uniprot_info(self, protein_name):
        """Fetch protein information from UniProt"""
        # ... UniProt API call ...
        pass
    
    def generate_network_summary(self, network, annotations):
        """Generate natural language summary of entire network"""
        # Count node types, pathways
        all_pathways = []
        all_processes = []
        for node, annot in annotations.items():
            all_pathways.extend(annot.get('pathways', []))
            all_processes.extend(annot.get('processes', []))
        
        from collections import Counter
        top_pathways = Counter(all_pathways).most_common(5)
        top_processes = Counter(all_processes).most_common(5)
        
        prompt = f"""
Summarize the following protein-protein interaction network:

Number of proteins: {network.number_of_nodes()}
Number of interactions: {network.number_of_edges()}

Top pathways represented:
{chr(10).join([f"- {pathway} ({count} proteins)" for pathway, count in top_pathways])}

Top biological processes:
{chr(10).join([f"- {process} ({count} proteins)" for process, count in top_processes])}

Generate a 1-paragraph summary describing the overall biological theme and significance of this network.
"""
        
        message = self.llm.messages.create(
            model="claude-3-5-sonnet-20241022",
            max_tokens=512,
            messages=[{"role": "user", "content": prompt}]
        )
        
        return message.content[0].text

# Example Usage
import networkx as nx

# Load PPI network
ppi_network = nx.read_edgelist("ppi_network.txt")

# Annotate
annotator = NetworkAnnotator(llm_client)
annotations = annotator.annotate_network(ppi_network, node_list=list(ppi_network.nodes())[:50])

# Generate summary
summary = annotator.generate_network_summary(ppi_network, annotations)
print("Network Summary:")
print(summary)
