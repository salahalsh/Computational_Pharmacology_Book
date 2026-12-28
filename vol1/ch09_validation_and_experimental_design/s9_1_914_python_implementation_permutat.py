# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.1 In Silico Validation Strategies > 9.1.4 Python Implementation: Permutation Testing
# Source file: section_9_1_in_silico_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

import networkx as nx
from scipy.stats import mannwhitneyu, ks_2samp

class PermutationTester:
    """
    Permutation testing for network pharmacology significance.
    
    Tests network properties, enrichments, and associations.
    """
    
    def __init__(self, n_permutations=1000, random_state=42):
        self.n_permutations = n_permutations
        self.random_state = random_state
        np.random.seed(random_state)
    
    def test_hub_significance(self, network, hub_gene, metric='degree'):
        """
        Test if hub gene degree is significantly higher than random.
        
        Parameters
        ----------
        network : networkx.Graph
            Biological network
        hub_gene : str
            Gene to test
        metric : str
            Network metric ('degree', 'betweenness', 'closeness')
        
        Returns
        -------
        results : dict
            p-value and permutation distribution
        """
        print("\n" + "="*70)
        print("PERMUTATION TEST: HUB GENE SIGNIFICANCE")
        print("="*70)
        
        # Observed statistic
        if metric == 'degree':
            obs_value = network.degree(hub_gene)
            print(f"\n📊 Testing: {hub_gene} degree = {obs_value}")
        elif metric == 'betweenness':
            bc = nx.betweenness_centrality(network)
            obs_value = bc[hub_gene]
            print(f"\n📊 Testing: {hub_gene} betweenness = {obs_value:.4f}")
        elif metric == 'closeness':
            cc = nx.closeness_centrality(network)
            obs_value = cc[hub_gene]
            print(f"\n📊 Testing: {hub_gene} closeness = {obs_value:.4f}")
        
        # Permutation test: randomize edges (degree-preserving)
        null_distribution = []
        
        print(f"\n🔄 Running {self.n_permutations} permutations...")
        
        for i in range(self.n_permutations):
            # Random network (same degree sequence)
            random_net = self._randomize_network(network)
            
            # Compute metric on random network
            if metric == 'degree':
                null_value = random_net.degree(hub_gene)
            elif metric == 'betweenness':
                bc_rand = nx.betweenness_centrality(random_net)
                null_value = bc_rand[hub_gene]
            elif metric == 'closeness':
                cc_rand = nx.closeness_centrality(random_net)
                null_value = cc_rand[hub_gene]
            
            null_distribution.append(null_value)
            
            if (i+1) % 200 == 0:
                print(f"  Progress: {i+1}/{self.n_permutations}")
        
        null_distribution = np.array(null_distribution)
        
        # p-value (one-tailed, upper tail); (b+1)/(N+1) so p is never exactly 0
        p_value = (np.sum(null_distribution >= obs_value) + 1) / (len(null_distribution) + 1)
        
        print(f"\n🎯 Results:")
        print(f"  Observed {metric}: {obs_value:.4f}")
        print(f"  Null mean ± SD: {null_distribution.mean():.4f} ± {null_distribution.std():.4f}")
        print(f"  p-value: {p_value:.4f}")
        
        if p_value < 0.001:
            print(f"  ✓✓✓ Highly significant (p < 0.001)")
        elif p_value < 0.01:
            print(f"  ✓✓ Very significant (p < 0.01)")
        elif p_value < 0.05:
            print(f"  ✓ Significant (p < 0.05)")
        else:
            print(f"  × Not significant (p >= 0.05)")
        
        print("\n" + "="*70)
        
        return {
            'observed': obs_value,
            'null_distribution': null_distribution,
            'p_value': p_value,
            'significant': p_value < 0.05
        }
    
    def _randomize_network(self, G):
        """
        Degree-preserving edge randomization.
        
        Swaps edges while maintaining degree distribution.
        """
        # Create copy
        G_rand = G.copy()
        
        edges = list(G_rand.edges())
        n_swaps = len(edges) * 10  # 10x edges for thorough mixing
        
        for _ in range(n_swaps):
            # Select two random edges
            if len(edges) < 2:
                break
            
            edge1, edge2 = np.random.choice(len(edges), size=2, replace=False)
            (a, b) = edges[edge1]
            (c, d) = edges[edge2]
            
            # Swap: (a,b) + (c,d) → (a,d) + (c,b)
            if a != c and a != d and b != c and b != d:
                if not G_rand.has_edge(a, d) and not G_rand.has_edge(c, b):
                    G_rand.remove_edge(a, b)
                    G_rand.remove_edge(c, d)
                    G_rand.add_edge(a, d)
                    G_rand.add_edge(c, b)
                    
                    # Update edge list
                    edges[edge1] = (a, d)
                    edges[edge2] = (c, b)
        
        return G_rand
    
    def test_pathway_enrichment(self, genes_of_interest, pathway_genes, 
                                total_genes=20000):
        """
        Test pathway enrichment via permutation.
        
        Parameters
        ----------
        genes_of_interest : list
            Query gene set (e.g., upregulated genes)
        pathway_genes : list
            Pathway gene set (e.g., apoptosis genes)
        total_genes : int
            Total genes in genome/analysis
        
        Returns
        -------
        results : dict
            Enrichment p-value
        """
        print("\n" + "="*70)
        print("PERMUTATION TEST: PATHWAY ENRICHMENT")
        print("="*70)
        
        # Observed overlap
        genes_of_interest = set(genes_of_interest)
        pathway_genes = set(pathway_genes)
        
        obs_overlap = len(genes_of_interest.intersection(pathway_genes))
        
        print(f"\n📊 Query set: {len(genes_of_interest)} genes")
        print(f"📊 Pathway: {len(pathway_genes)} genes")
        print(f"📊 Observed overlap: {obs_overlap} genes")
        
        # Permutation: randomly select genes
        null_distribution = []
        
        print(f"\n🔄 Running {self.n_permutations} permutations...")
        
        # All genes (simplified: use indices)
        all_genes = list(range(total_genes))
        pathway_indices = [i for i, g in enumerate(all_genes) if i < len(pathway_genes)]
        
        for i in range(self.n_permutations):
            # Random gene set (same size as query)
            random_genes = set(np.random.choice(all_genes, 
                                                size=len(genes_of_interest), 
                                                replace=False))
            
            # Count overlap with pathway
            random_overlap = len(random_genes.intersection(set(pathway_indices)))
            null_distribution.append(random_overlap)
            
            if (i+1) % 200 == 0:
                print(f"  Progress: {i+1}/{self.n_permutations}")
        
        null_distribution = np.array(null_distribution)
        
        # p-value
        p_value = np.mean(null_distribution >= obs_overlap)
        
        # Fold enrichment
        expected_overlap = null_distribution.mean()
        fold_enrichment = obs_overlap / expected_overlap if expected_overlap > 0 else np.inf
        
        print(f"\n🎯 Results:")
        print(f"  Observed overlap: {obs_overlap}")
        print(f"  Expected overlap: {expected_overlap:.2f} ± {null_distribution.std():.2f}")
        print(f"  Fold enrichment: {fold_enrichment:.2f}x")
        print(f"  p-value: {p_value:.4f}")
        
        if p_value < 0.001:
            print(f"  ✓✓✓ Highly enriched (p < 0.001)")
        elif p_value < 0.05:
            print(f"  ✓ Significantly enriched (p < 0.05)")
        else:
            print(f"  × Not enriched (p >= 0.05)")
        
        print("\n" + "="*70)
        
        return {
            'observed_overlap': obs_overlap,
            'expected_overlap': expected_overlap,
            'fold_enrichment': fold_enrichment,
            'null_distribution': null_distribution,
            'p_value': p_value,
            'significant': p_value < 0.05
        }
    
    def test_label_association(self, network, labels, label_of_interest):
        """
        Test if labeled nodes are enriched in hubs via permutation.
        
        Parameters
        ----------
        network : networkx.Graph
            Network
        labels : dict
            {node: label} mapping
        label_of_interest : str
            Label to test (e.g., 'disease_gene')
        
        Returns
        -------
        results : dict
            Association test results
        """
        print("\n" + "="*70)
        print("PERMUTATION TEST: LABEL-NETWORK ASSOCIATION")
        print("="*70)
        
        # Observed: mean degree of labeled nodes
        labeled_nodes = [n for n, l in labels.items() if l == label_of_interest]
        labeled_degrees = [network.degree(n) for n in labeled_nodes]
        obs_mean_degree = np.mean(labeled_degrees)
        
        print(f"\n📊 Label: '{label_of_interest}'")
        print(f"📊 Labeled nodes: {len(labeled_nodes)}")
        print(f"📊 Observed mean degree: {obs_mean_degree:.2f}")
        
        # Permutation: randomize labels
        all_nodes = list(network.nodes())
        null_distribution = []
        
        print(f"\n🔄 Running {self.n_permutations} permutations...")
        
        for i in range(self.n_permutations):
            # Random sample (same size)
            random_nodes = np.random.choice(all_nodes, size=len(labeled_nodes), 
                                           replace=False)
            random_degrees = [network.degree(n) for n in random_nodes]
            null_mean = np.mean(random_degrees)
            
            null_distribution.append(null_mean)
            
            if (i+1) % 200 == 0:
                print(f"  Progress: {i+1}/{self.n_permutations}")
        
        null_distribution = np.array(null_distribution)
        
        # p-value (two-tailed)
        p_value = np.mean(np.abs(null_distribution - null_distribution.mean()) >= 
                         np.abs(obs_mean_degree - null_distribution.mean()))
        
        print(f"\n🎯 Results:")
        print(f"  Observed mean degree: {obs_mean_degree:.2f}")
        print(f"  Null mean degree: {null_distribution.mean():.2f} ± {null_distribution.std():.2f}")
        print(f"  Difference: {obs_mean_degree - null_distribution.mean():+.2f}")
        print(f"  p-value: {p_value:.4f}")
        
        if p_value < 0.05:
            if obs_mean_degree > null_distribution.mean():
                print(f"  ✓ Labeled nodes are HUBS (p < 0.05)")
            else:
                print(f"  ✓ Labeled nodes are PERIPHERY (p < 0.05)")
        else:
            print(f"  × No significant association (p >= 0.05)")
        
        print("\n" + "="*70)
        
        return {
            'observed_mean': obs_mean_degree,
            'null_mean': null_distribution.mean(),
            'null_distribution': null_distribution,
            'p_value': p_value,
            'significant': p_value < 0.05
        }

# Example usage
print("\n" + "="*70)
print("EXAMPLE: PERMUTATION TESTS FOR NETWORK PROPERTIES")
print("="*70)

# Create example network (scale-free)
np.random.seed(42)
G = nx.barabasi_albert_graph(n=100, m=3, seed=42)

# Add gene names
gene_mapping = {i: f'Gene_{i}' for i in G.nodes()}
G = nx.relabel_nodes(G, gene_mapping)

# Initialize tester
tester = PermutationTester(n_permutations=1000, random_state=42)

# Test 1: Hub gene significance
hub_gene = 'Gene_0'  # First node (highest degree in BA model)
hub_results = tester.test_hub_significance(G, hub_gene, metric='degree')

# Test 2: Pathway enrichment
# Simulate upregulated genes (top 20 degree)
degrees = dict(G.degree())
top_genes = sorted(degrees, key=degrees.get, reverse=True)[:20]

# Simulate pathway (random 30 genes)
pathway_genes = [f'Gene_{i}' for i in np.random.choice(100, 30, replace=False)]

enrichment_results = tester.test_pathway_enrichment(top_genes, pathway_genes, 
                                                    total_genes=100)

# Test 3: Disease gene association with hubs
# Simulate disease labels (biased toward hubs)
labels = {}
for node in G.nodes():
    # Higher degree → higher probability of disease label
    prob = min(0.5, degrees[node] / max(degrees.values()))
    labels[node] = 'disease' if np.random.rand() < prob else 'normal'

association_results = tester.test_label_association(G, labels, 'disease')
