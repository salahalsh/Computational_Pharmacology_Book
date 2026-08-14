# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 5: Infer Cell-Cell Communication Networks (45 minutes) > Step 5.4: Aggregate to Spatial Domain Level
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def aggregate_ccc_by_domain(ccc_results, adata):
    """
    Aggregate spot-level CCC to spatial domain level.
    
    Why aggregate?
    - Spot-to-spot is too granular (thousands of interactions)
    - Domains represent tissue regions (more interpretable)
    - Example: "Tumor domain → Stroma domain: TGFβ signaling"
    """
    print("\n" + "="*60)
    print("AGGREGATING TO SPATIAL DOMAINS")
    print("="*60)
    
    print("\n📌 Aggregating spot-level CCC to domains...")
    
    if len(ccc_results) == 0:
        print("  ⚠️  No CCC results to aggregate")
        return None
    
    # Map spots to domains
    spot_to_domain = adata.obs['spatial_domain'].values
    
    ccc_results['sender_domain'] = ccc_results['sender_spot'].map(
        lambda x: spot_to_domain[x]
    )
    ccc_results['receiver_domain'] = ccc_results['receiver_spot'].map(
        lambda x: spot_to_domain[x]
    )
    
    # Aggregate by sender domain, receiver domain, and pathway
    domain_ccc = ccc_results.groupby(
        ['sender_domain', 'receiver_domain', 'pathway']
    )['strength'].sum().reset_index()
    
    domain_ccc = domain_ccc.sort_values('strength', ascending=False)
    
    print(f"\n📊 Domain-Level Communication:")
    print(f"  Total domain pairs: {len(domain_ccc)}")
    print(f"\n  Top 10 domain interactions:")
    
    for rank, (_, row) in enumerate(domain_ccc.head(10).iterrows(), 1):
        print(f"    {rank}. Domain {row['sender_domain']} → Domain {row['receiver_domain']}")
        print(f"       Pathway: {row['pathway']}, Strength: {row['strength']:.2f}")
    
    print("\n" + "="*60)
    
    return domain_ccc

# Aggregate to domains
domain_ccc = aggregate_ccc_by_domain(ccc_results, adata)
