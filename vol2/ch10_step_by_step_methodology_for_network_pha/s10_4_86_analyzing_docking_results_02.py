# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.6 Analyzing Docking Results
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def visualize_docking_pymol(receptor_pdb, docked_ligand_pdbqt, 
                            output_image='docking_pose.png'):
    """
    Create PyMOL visualization script for docking results
    
    Parameters:
    -----------
    receptor_pdb : str
        Protein PDB file
    docked_ligand_pdbqt : str
        Docked ligand PDBQT file (from Vina output)
    output_image : str
        Output image filename
        
    Returns:
    --------
    str : PyMOL script filename
    """
    # Convert PDBQT to PDB for visualization
    ligand_pdb = docked_ligand_pdbqt.replace('.pdbqt', '_vis.pdb')
    cmd = f"obabel {docked_ligand_pdbqt} -O {ligand_pdb}"
    subprocess.run(cmd, shell=True, capture_output=True)
    
    # Create PyMOL script
    script = f"""# PyMOL visualization script
# Load structures
load {receptor_pdb}, protein
load {ligand_pdb}, ligand

# Style protein
hide everything, protein
show cartoon, protein
color cyan, protein

# Style ligand
hide everything, ligand
show sticks, ligand
color magenta, ligand
set stick_radius, 0.15, ligand

# Show binding site residues (within 5Å of ligand)
select binding_site, protein within 5 of ligand
show sticks, binding_site
color yellow, binding_site

# Add labels for key interactions
distance hbonds, protein, ligand, 3.5
hide labels, hbonds

# View settings
bg_color white
set ray_shadows, 0
set antialias, 2

# Orient view
zoom ligand, 5

# Save image
png {output_image}, width=1200, height=1200, dpi=300, ray=1

quit
"""
    
    script_file = 'pymol_visualization.pml'
    with open(script_file, 'w') as f:
        f.write(script)
    
    print(f"✅ PyMOL script created: {script_file}")
    print(f"   Run: pymol {script_file}")
    print(f"   Or: pymol -c {script_file}  (command-line mode)")
    
    # Optionally run PyMOL automatically
    # subprocess.run(f"pymol -c {script_file}", shell=True)
    
    return script_file

# Example usage:
script = visualize_docking_pymol(
    'protein_clean.pdb',
    'metformin_docked.pdbqt',
    'metformin_ampk_binding.png'
)
