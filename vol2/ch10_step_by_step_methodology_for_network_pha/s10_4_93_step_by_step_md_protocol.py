# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.2 Step 9: Molecular Dynamics (MD) Simulations > 9.3 Step-by-Step MD Protocol
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def prepare_complex_for_md(protein_pdb, ligand_pdb, output='complex.pdb'):
    """
    Combine protein and ligand into single PDB for MD
    
    Parameters:
    -----------
    protein_pdb : str
        Protein PDB file
    ligand_pdb : str
        Ligand PDB file
    output : str
        Output complex PDB
        
    Returns:
    --------
    str : Output filename
    """
    with open(output, 'w') as out:
        # Write protein
        with open(protein_pdb) as f:
            for line in f:
                if line.startswith('ATOM') or line.startswith('HETATM'):
                    out.write(line)
        
        # Write TER between protein and ligand
        out.write('TER\n')
        
        # Write ligand
        with open(ligand_pdb) as f:
            for line in f:
                if line.startswith('ATOM') or line.startswith('HETATM'):
                    # Change ATOM to HETATM for ligand
                    if line.startswith('ATOM'):
                        line = 'HETATM' + line[6:]
                    out.write(line)
        
        out.write('END\n')
    
    print(f"✅ Complex prepared: {output}")
    
    return output

# Example:
complex_file = prepare_complex_for_md('protein_clean.pdb', 'ligand_pose1.pdb')
