# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.7 Batch Docking for Multiple Compounds
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def batch_docking(receptor, ligand_list, center, box_size=(20,20,20), 
                  output_dir='docking_results'):
    """
    Perform docking for multiple ligands
    
    Parameters:
    -----------
    receptor : str
        Receptor PDBQT file
    ligand_list : list
        List of ligand PDBQT files
    center : tuple
        Binding site center (x, y, z)
    box_size : tuple
        Grid box size
    output_dir : str
        Output directory
        
    Returns:
    --------
    pandas.DataFrame : Summary of all docking results
    """
    import os
    import pandas as pd
    
    os.makedirs(output_dir, exist_ok=True)
    
    all_results = []
    
    for ligand in ligand_list:
        ligand_name = os.path.basename(ligand).replace('.pdbqt', '')
        output_file = f"{output_dir}/{ligand_name}_docked.pdbqt"
        
        print(f"\n{'='*60}")
        print(f"Docking: {ligand_name}")
        print(f"{'='*60}")
        
        # Create config
        config = create_vina_config(
            center=center,
            box_size=box_size,
            receptor=receptor,
            ligand=ligand,
            output=output_file,
            exhaustiveness=8
        )
        
        # Run docking
        vina_output = run_vina_docking(config, cpu=4)
        
        if vina_output:
            # Parse results
            results = parse_vina_output(vina_output)
            
            if not results.empty:
                # Add ligand name
                results['ligand'] = ligand_name
                
                # Keep best pose only
                best = results.iloc[0]
                all_results.append({
                    'ligand': ligand_name,
                    'affinity': best['affinity_kcal_mol'],
                    'output_file': output_file
                })
    
    # Create summary DataFrame
    summary = pd.DataFrame(all_results)
    summary = summary.sort_values('affinity')
    
    # Save summary
    summary.to_csv(f"{output_dir}/docking_summary.csv", index=False)
    
    print(f"\n{'='*60}")
    print(f"BATCH DOCKING COMPLETE")
    print(f"{'='*60}")
    print(f"✅ Total ligands docked: {len(all_results)}")
    print(f"📊 Summary saved: {output_dir}/docking_summary.csv")
    print(f"\n🏆 Top 5 Binders:")
    print(summary.head())
    
    return summary

# Example: Dock all TCM compounds
ligands = [
    'ligands_prepared/Berberine.pdbqt',
    'ligands_prepared/Baicalein.pdbqt',
    'ligands_prepared/Quercetin.pdbqt',
    'ligands_prepared/Curcumin.pdbqt'
]

summary = batch_docking(
    receptor='protein_prepared.pdbqt',
    ligand_list=ligands,
    center=(10.5, 22.3, 15.8),
    box_size=(20, 20, 20),
    output_dir='AMPK_TCM_docking'
)
