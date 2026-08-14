# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.4 Phase 3: Molecular Validation > 10.4.1 Step 8: Molecular Docking > 8.3 Ligand Preparation
# Source file: chapter_10_section_4_phase3_validation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import subprocess
import os

def prepare_ligands_batch(ligand_smiles_dict, output_dir='ligands_prepared'):
    """
    Prepare multiple ligands for docking
    
    Parameters:
    -----------
    ligand_smiles_dict : dict
        {compound_name: SMILES_string}
    output_dir : str
        Directory for output files
        
    Returns:
    --------
    list : Successfully prepared ligand files
    """
    os.makedirs(output_dir, exist_ok=True)
    
    prepared_ligands = []
    
    for name, smiles in ligand_smiles_dict.items():
        try:
            # Generate 3D structure
            pdb_file = f"{output_dir}/{name}.pdb"
            mol = smiles_to_3d(smiles, pdb_file)
            
            if mol is None:
                continue
            
            # Convert to PDBQT
            pdbqt_file = f"{output_dir}/{name}.pdbqt"
            cmd = f"obabel {pdb_file} -O {pdbqt_file} -h --partialcharge gasteiger"
            subprocess.run(cmd, shell=True, capture_output=True)
            
            if os.path.exists(pdbqt_file):
                prepared_ligands.append(pdbqt_file)
                print(f"✅ {name}: Prepared successfully")
            
        except Exception as e:
            print(f"❌ {name}: Error - {e}")
    
    print(f"\n📊 Summary: {len(prepared_ligands)}/{len(ligand_smiles_dict)} ligands prepared")
    
    return prepared_ligands

# Example: Prepare multiple TCM compounds
tcm_compounds = {
    'Berberine': 'COc1ccc2cc3[n+](cc2c1OC)CCc4cc5OCOc5cc4-3',
    'Baicalein': 'O=C1CC(c2ccc(O)c(O)c2)Oc3cc(O)cc(O)c13',
    'Quercetin': 'O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12',
    'Curcumin': 'COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O'
}

prepared = prepare_ligands_batch(tcm_compounds)
