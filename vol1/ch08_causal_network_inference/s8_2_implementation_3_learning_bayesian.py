# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.2 Methods for Causal Discovery > 8.2.4 Python Implementation: Bayesian Networks > Implementation 3: Learning Bayesian Network Structure
# Source file: section_8_2_methods_causal_discovery.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pgmpy.estimators import HillClimbSearch, BicScore, K2Score
from pgmpy.models import BayesianNetwork
from pgmpy.estimators import MaximumLikelihoodEstimator
from pgmpy.inference import VariableElimination
import networkx as nx

def learn_bayesian_network(data, method='hc', score='bic'):
    """
    Learn Bayesian network structure from data.
    
    Parameters
    ----------
    data : DataFrame
        Gene expression data (samples × genes)
    method : str
        Structure learning method ('hc' for hill climbing)
    score : str
        Scoring function ('bic' or 'k2')
    
    Returns
    -------
    model : BayesianNetwork
        Learned Bayesian network
    """
    print("\n" + "="*70)
    print("LEARNING BAYESIAN NETWORK STRUCTURE")
    print("="*70)
    
    print(f"\n📊 Data: {data.shape[0]} samples × {data.shape[1]} genes")
    print(f"  Method: {method.upper()}")
    print(f"  Score: {score.upper()}")
    
    # Choose score function
    if score == 'bic':
        scoring_method = BicScore(data)
    elif score == 'k2':
        scoring_method = K2Score(data)
    else:
        raise ValueError("Score must be 'bic' or 'k2'")
    
    # Structure learning
    print(f"\n🔍 Searching for optimal DAG structure...")
    if method == 'hc':
        searcher = HillClimbSearch(data, scoring_method=scoring_method)
        best_model = searcher.estimate()
    else:
        raise ValueError("Method must be 'hc'")
    
    # Create Bayesian Network
    model = BayesianNetwork(best_model.edges())
    
    # Learn parameters (CPDs)
    print(f"\n📈 Learning conditional probability distributions...")
    model.fit(data, estimator=MaximumLikelihoodEstimator)
    
    # Summary
    print(f"\n✓ Learned Network:")
    print(f"  Nodes: {len(model.nodes())}")
    print(f"  Edges: {len(model.edges())}")
    print(f"  Network density: {len(model.edges()) / (len(model.nodes()) * (len(model.nodes()) - 1)):.3f}")
    
    # NOTE: hill climbing returns ONE DAG; its directed edges represent the learned
    # dependence structure (a single member of the Markov equivalence class / CPDAG),
    # NOT verified causal directions. Reversible edges may appear in either orientation.
    print(f"\n🔗 Learned edges (dependence structure - one DAG from the equivalence class):")
    for edge in model.edges():
        print(f"  {edge[0]} - {edge[1]}  (learned orientation; reversible within the CPDAG)")
    
    print("\n" + "="*70)
    
    return model

def interventional_query(model, data, intervention, target):
    """
    Perform interventional query: P(target | do(intervention))
    
    Parameters
    ----------
    model : BayesianNetwork
        Learned Bayesian network
    data : DataFrame
        Data used for learning
    intervention : dict
        Intervention {gene: value}
    target : str
        Target gene to query
    
    Returns
    -------
    distribution : dict
        Posterior distribution of target
    """
    print("\n" + "="*70)
    print("INTERVENTIONAL QUERY: Causal Effect")
    print("="*70)
    
    print(f"\n🔬 Query: P({target} | do({list(intervention.keys())[0]} = {list(intervention.values())[0]}))")
    
    # Create inference object
    inference = VariableElimination(model)
    
    # Remove incoming edges to intervention node (do-operator)
    intervened_model = model.copy()
    intervention_node = list(intervention.keys())[0]
    
    # Get parents and remove edges
    parents = list(intervened_model.get_parents(intervention_node))
    for parent in parents:
        if intervened_model.has_edge(parent, intervention_node):
            intervened_model.remove_edge(parent, intervention_node)
    
    # Refit with intervention
    intervened_model.fit(data, estimator=MaximumLikelihoodEstimator)
    
    # Query
    inference_intervened = VariableElimination(intervened_model)
    result = inference_intervened.query(variables=[target], evidence=intervention)
    
    print(f"\n📊 Result:")
    print(result)
    
    print("\n💡 Interpretation:")
    print(f"  This equals the CAUSAL effect of setting {intervention_node}={list(intervention.values())[0]}")
    print(f"  ONLY IF the network is interpreted causally (a causal BN with correctly oriented edges).")
    print(f"  That assumption is NOT supplied by the observational fit - here it is granted because")
    print(f"  the data were simulated from a known causal model. It differs from the observational")
    print(f"  quantity P({target} | {intervention_node}={list(intervention.values())[0]}).")
    
    print("\n" + "="*70)
    
    return result

# Example: Learn network from gene expression data
print("\n=== Example: Learning Bayesian Network ===")

# Simulate gene expression data. Because WE generate the data, we know the true
# causal DAG. From the OBSERVATIONAL data below, structure learning can recover only
# the Markov equivalence class (CPDAG) - some edges of the learned DAG may be reversed
# relative to the truth yet be statistically indistinguishable from it.
np.random.seed(456)
n_samples = 500
n_genes = 5

# True (data-generating) causal structure:
# Gene1 → Gene2, Gene1 → Gene3
# Gene2 → Gene4
# Gene3 → Gene5

# Generate data
gene1 = np.random.normal(50, 10, n_samples)
gene2 = 0.7 * gene1 + np.random.normal(0, 5, n_samples)
gene3 = 0.6 * gene1 + np.random.normal(0, 5, n_samples)
gene4 = 0.8 * gene2 + np.random.normal(0, 5, n_samples)
gene5 = 0.7 * gene3 + np.random.normal(0, 5, n_samples)

# Discretize for Bayesian network (low, medium, high)
def discretize(x):
    return pd.cut(x, bins=3, labels=['Low', 'Med', 'High'])

data_bn = pd.DataFrame({
    'Gene1': discretize(gene1),
    'Gene2': discretize(gene2),
    'Gene3': discretize(gene3),
    'Gene4': discretize(gene4),
    'Gene5': discretize(gene5)
})

# Learn network
learned_model = learn_bayesian_network(data_bn, method='hc', score='bic')

# Visualize
fig, axes = plt.subplots(1, 2, figsize=(16, 6))

# Learned network
ax = axes[0]
G = nx.DiGraph(learned_model.edges())
pos = nx.spring_layout(G, seed=42)
nx.draw_networkx_nodes(G, pos, node_color='lightgreen', 
                      node_size=2000, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=12, 
                       font_weight='bold', ax=ax)
nx.draw_networkx_edges(G, pos, edge_color='gray', 
                      arrows=True, arrowsize=20, 
                      arrowstyle='->', width=2, ax=ax)
ax.set_title('Learned Network\n(one DAG from the Markov equivalence class)', 
            fontweight='bold', fontsize=14)
ax.axis('off')

# True network
ax = axes[1]
true_edges = [('Gene1', 'Gene2'), ('Gene1', 'Gene3'), 
              ('Gene2', 'Gene4'), ('Gene3', 'Gene5')]
G_true = nx.DiGraph(true_edges)
pos_true = nx.spring_layout(G_true, seed=42)
nx.draw_networkx_nodes(G_true, pos_true, node_color='lightcoral', 
                      node_size=2000, ax=ax)
nx.draw_networkx_labels(G_true, pos_true, font_size=12, 
                       font_weight='bold', ax=ax)
nx.draw_networkx_edges(G_true, pos_true, edge_color='gray', 
                      arrows=True, arrowsize=20, 
                      arrowstyle='->', width=2, ax=ax)
ax.set_title('True (Data-Generating) Causal Structure', 
            fontweight='bold', fontsize=14)
ax.axis('off')

plt.tight_layout()
plt.show()

# Interventional query.
# CAVEAT: do()-surgery is meaningful only for a CAUSAL BN. We apply it here because the
# data were simulated from a KNOWN causal model, so we know the true orientations and can
# impose them before interpreting the query causally (hill climbing alone may return an edge
# REVERSED relative to truth, since the true DAG has no v-structures and a large equivalence
# class). With real observational data, one must FIRST supply the causal orientation (via
# interventions or background knowledge) before a do()-query can be interpreted causally.
print("\n\n=== Interventional Query Example ===")
intervention_result = interventional_query(
    learned_model, data_bn, 
    intervention={'Gene1': 'High'}, 
    target='Gene4'
)
