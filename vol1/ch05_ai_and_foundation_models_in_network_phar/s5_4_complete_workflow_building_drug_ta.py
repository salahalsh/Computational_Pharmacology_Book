# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.4 Large Language Models in Network Pharmacology > 5.4.4 Knowledge Graph Construction > Complete Workflow: Building Drug-Target-Disease Knowledge Graph
# Source file: section_5_4_large_language_models.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import json
from collections import defaultdict

# Step 1: Extract Entities and Relations from Literature Corpus

class KnowledgeGraphBuilder:
    def __init__(self):
        self.graph = nx.MultiDiGraph()
        self.entity_counts = defaultdict(int)
        self.relation_evidence = defaultdict(list)
    
    def process_corpus(self, abstracts):
        """
        Process corpus of abstracts to extract entities and relations.
        
        Args:
            abstracts: List of dicts with keys: 'pmid', 'title', 'abstract'
        """
        for paper in abstracts:
            pmid = paper['pmid']
            text = f"{paper['title']} {paper['abstract']}"
            
            # Extract entities
            entities = extract_entities(text)  # From NER pipeline
            
            # Extract relations
            # Generate all entity pairs
            all_entities = []
            for entity_type, entity_list in entities.items():
                for entity in entity_list:
                    all_entities.append((entity, entity_type))
            
            # Check pairwise relations
            for i, (e1, t1) in enumerate(all_entities):
                for e2, t2 in all_entities[i+1:]:
                    # Only extract meaningful pairs (e.g., drug-target, gene-disease)
                    if self._is_meaningful_pair(t1, t2):
                        relation = extract_relation(text, e1, e2)
                        
                        if relation != "NO_RELATION":
                            # Add to knowledge graph
                            self.add_triple(e1, relation, e2, evidence=pmid)
    
    def _is_meaningful_pair(self, type1, type2):
        """Filter entity pairs likely to have meaningful relations"""
        meaningful_pairs = [
            ("DRUG", "GENE"),
            ("DRUG", "PROTEIN"),
            ("DRUG", "DISEASE"),
            ("GENE", "DISEASE"),
            ("GENE", "PATHWAY"),
            ("PROTEIN", "PROTEIN"),
        ]
        return (type1, type2) in meaningful_pairs or (type2, type1) in meaningful_pairs
    
    def add_triple(self, subject, predicate, object, evidence=None, confidence=1.0):
        """Add (subject, predicate, object) triple to knowledge graph"""
        # Add nodes
        self.graph.add_node(subject, type=self._infer_type(subject))
        self.graph.add_node(object, type=self._infer_type(object))
        
        # Add edge
        self.graph.add_edge(subject, object, relation=predicate, confidence=confidence)
        
        # Store evidence
        if evidence:
            self.relation_evidence[(subject, predicate, object)].append(evidence)
    
    def _infer_type(self, entity):
        """Infer entity type (heuristic or from NER output)"""
        # Simplified heuristic
        if entity.isupper() and len(entity) < 10:
            return "GENE"
        elif entity.lower().endswith("mab"):
            return "DRUG"
        else:
            return "UNKNOWN"
    
    def query_paths(self, source, target, max_length=3):
        """Find all paths between two entities"""
        try:
            paths = nx.all_simple_paths(self.graph, source, target, cutoff=max_length)
            return list(paths)
        except nx.NetworkXNoPath:
            return []
    
    def export_to_neo4j(self, uri, user, password):
        """Export knowledge graph to Neo4j graph database"""
        from neo4j import GraphDatabase
        
        driver = GraphDatabase.driver(uri, auth=(user, password))
        
        with driver.session() as session:
            # Create nodes
            for node, data in self.graph.nodes(data=True):
                session.run(
                    "MERGE (n:Entity {name: $name, type: $type})",
                    name=node, type=data.get('type', 'UNKNOWN')
                )
            
            # Create relationships
            for u, v, data in self.graph.edges(data=True):
                relation = data['relation']
                confidence = data.get('confidence', 1.0)
                session.run(
                    f"MATCH (a:Entity {{name: $source}}), (b:Entity {{name: $target}}) "
                    f"MERGE (a)-[r:{relation} {{confidence: $conf}}]->(b)",
                    source=u, target=v, conf=confidence
                )
        
        driver.close()
    
    def export_to_json(self, filename):
        """Export knowledge graph to JSON format"""
        graph_data = {
            "nodes": [
                {"id": node, "type": data.get('type', 'UNKNOWN')}
                for node, data in self.graph.nodes(data=True)
            ],
            "edges": [
                {
                    "source": u,
                    "target": v,
                    "relation": data['relation'],
                    "confidence": data.get('confidence', 1.0),
                    "evidence": self.relation_evidence.get((u, data['relation'], v), [])
                }
                for u, v, data in self.graph.edges(data=True)
            ]
        }
        
        with open(filename, 'w') as f:
            json.dump(graph_data, f, indent=2)

# Example Usage
builder = KnowledgeGraphBuilder()

# Process abstracts
abstracts = fetch_pubmed_abstracts("TP53 AND cancer AND drug", max_results=100)
builder.process_corpus(abstracts)

# Query knowledge graph
paths = builder.query_paths("TP53", "breast cancer")
print(f"Found {len(paths)} paths from TP53 to breast cancer")

# Export
builder.export_to_json("drug_target_disease_kg.json")
