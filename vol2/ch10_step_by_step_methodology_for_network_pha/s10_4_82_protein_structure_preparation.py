# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.2 Protein Structure Preparation
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from Bio.PDB import PDBParser, PDBIO, Select

class ProteinSelector(Select):
    """Select only protein atoms, remove water and ligands"""
    def accept_residue(self, residue):
        # Keep standard amino acids only
        return residue.get_id()[0] == ' '

def prepare_protein(input_pdb, output_pdb, chain='A'):
    """
    Clean PDB file for docking
    
    Parameters:
    -----------
    input_pdb : str
        Input PDB filename
    output_pdb : str
        Output cleaned PDB filename
    chain : str
        Chain to keep (default 'A')
        
    Returns:
    --------
    None
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('protein', input_pdb)
    
    # Keep only specified chain
    chains_to_remove = []
    for model in structure:
        for chain_obj in model:
            if chain_obj.id != chain:
                chains_to_remove.append(chain_obj.id)
    
    for model in structure:
        for chain_id in chains_to_remove:
            model.detach_child(chain_id)
    
    # Save cleaned structure
    io = PDBIO()
    io.set_structure(structure)
    io.save(output_pdb, ProteinSelector())
    
    print(f"✅ Cleaned protein saved: {output_pdb}")
    print(f"   - Removed water molecules")
    print(f"   - Removed ligands")
    print(f"   - Kept chain {chain} only")

# Example usage:
prepare_protein('4CFE.pdb', 'protein_clean.pdb', chain='A')
