# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.5 Interactive Visualization Tools > Using Plotly for Interactive Networks
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

import plotly.graph_objects as go

def create_interactive_network(G):
    """
    Create interactive network visualization with Plotly.
    
    Note: Plotly required (pip install plotly)
    """
    # Layout
    pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Edge traces
    edge_x = []
    edge_y = []
    for edge in G.edges():
        x0, y0 = pos[edge[0]]
        x1, y1 = pos[edge[1]]
        edge_x.extend([x0, x1, None])
        edge_y.extend([y0, y1, None])
    
    edge_trace = go.Scatter(
        x=edge_x, y=edge_y,
        line=dict(width=0.5, color='#888'),
        hoverinfo='none',
        mode='lines',
        name='Edges'
    )
    
    # Node traces
    node_x = []
    node_y = []
    node_text = []
    node_colors = []
    
    module_color_map = {1: '#E69F00', 2: '#56B4E9', 3: '#009E73'}
    
    for node in G.nodes():
        x, y = pos[node]
        node_x.append(x)
        node_y.append(y)
        
        # Hover text
        degree = G.degree(node)
        module = G.nodes[node]['module']
        node_text.append(f"{node}<br>Module: {module}<br>Degree: {degree}")
        
        node_colors.append(module_color_map[G.nodes[node]['module_id']])
    
    node_trace = go.Scatter(
        x=node_x, y=node_y,
        mode='markers+text',
        text=[node for node in G.nodes()],
        textposition='top center',
        textfont=dict(size=8),
        hoverinfo='text',
        hovertext=node_text,
        marker=dict(
            size=15,
            color=node_colors,
            line=dict(width=2, color='black')
        ),
        name='Nodes'
    )
    
    # Create figure
    fig = go.Figure(data=[edge_trace, node_trace],
                   layout=go.Layout(
                       title='Interactive Protein-Protein Interaction Network',
                       titlefont=dict(size=16),
                       showlegend=True,
                       hovermode='closest',
                       margin=dict(b=0, l=0, r=0, t=40),
                       xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                       yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
                       plot_bgcolor='white'
                   ))
    
    # Display (in Jupyter) or save
    # fig.show()  # Uncomment to display interactively
    fig.write_html("interactive_network.html")
    print("✓ Interactive network saved to: interactive_network.html")
    print("  Open in web browser for interactive exploration")
    
    return fig

print("\n=== Interactive Network (Plotly) ===")
# Uncomment to generate interactive figure
# interactive_fig = create_interactive_network(G)
print("(Code available - requires plotly library)")
