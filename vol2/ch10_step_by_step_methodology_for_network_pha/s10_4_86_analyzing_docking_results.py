# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.6 Analyzing Docking Results
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def parse_vina_output(vina_output_text):
    """
    Parse AutoDock Vina output to extract binding affinities
    
    Parameters:
    -----------
    vina_output_text : str
        Standard output from Vina
        
    Returns:
    --------
    pandas.DataFrame : Binding modes with affinities
    """
    import pandas as pd
    import re
    
    # Find results table
    lines = vina_output_text.split('\n')
    results = []
    
    in_results = False
    for line in lines:
        if 'mode |   affinity' in line:
            in_results = True
            continue
        if in_results and line.strip().startswith('---'):
            continue
        if in_results and line.strip():
            # Parse line: "   1       -7.8       0.000      0.000"
            parts = line.split()
            if len(parts) >= 4 and parts[0].isdigit():
                results.append({
                    'mode': int(parts[0]),
                    'affinity_kcal_mol': float(parts[1]),
                    'rmsd_lb': float(parts[2]),
                    'rmsd_ub': float(parts[3])
                })
        if in_results and not line.strip():
            break
    
    df = pd.DataFrame(results)
    
    if not df.empty:
        print(f"✅ Parsed {len(df)} binding modes")
        print(f"   - Best affinity: {df['affinity_kcal_mol'].min():.2f} kcal/mol")
        print(f"   - Worst affinity: {df['affinity_kcal_mol'].max():.2f} kcal/mol")
    
    return df

# Example usage:
results_df = parse_vina_output(output)
print(results_df.head())
