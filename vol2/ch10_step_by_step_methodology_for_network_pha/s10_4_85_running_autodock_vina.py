# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.5 Running AutoDock Vina
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def create_vina_config(center, box_size=(20, 20, 20), 
                       receptor='protein_prepared.pdbqt',
                       ligand='ligand.pdbqt',
                       output='output.pdbqt',
                       exhaustiveness=8):
    """
    Create AutoDock Vina configuration file
    
    Parameters:
    -----------
    center : tuple
        (x, y, z) coordinates of binding site center
    box_size : tuple
        (size_x, size_y, size_z) in Angstroms (default 20x20x20)
    receptor : str
        Receptor PDBQT filename
    ligand : str
        Ligand PDBQT filename
    output : str
        Output PDBQT filename
    exhaustiveness : int
        Search exhaustiveness (default 8, higher = more thorough)
        
    Returns:
    --------
    str : Configuration filename
    """
    config_content = f"""receptor = {receptor}
ligand = {ligand}

center_x = {center[0]:.3f}
center_y = {center[1]:.3f}
center_z = {center[2]:.3f}

size_x = {box_size[0]}
size_y = {box_size[1]}
size_z = {box_size[2]}

out = {output}

exhaustiveness = {exhaustiveness}
"""
    
    config_file = 'vina_config.txt'
    with open(config_file, 'w') as f:
        f.write(config_content)
    
    print(f"✅ Vina config file created: {config_file}")
    print(f"   - Center: ({center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f})")
    print(f"   - Box size: {box_size[0]} x {box_size[1]} x {box_size[2]} Å")
    print(f"   - Exhaustiveness: {exhaustiveness}")
    
    return config_file

# Example usage:
config = create_vina_config(
    center=(10.5, 22.3, 15.8),
    box_size=(20, 20, 20),
    receptor='protein_prepared.pdbqt',
    ligand='metformin.pdbqt',
    output='metformin_docked.pdbqt',
    exhaustiveness=8
)
