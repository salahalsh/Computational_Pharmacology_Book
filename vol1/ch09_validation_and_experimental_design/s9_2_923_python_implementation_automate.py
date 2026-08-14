# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.2 Molecular Docking and Binding Affinity Prediction > 9.2.3 Python Implementation: Automated Docking Workflow
# Source file: section_9_2_molecular_docking.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import os
import subprocess
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
import MDAnalysis as mda
from Bio.PDB import PDBParser, PDBIO, Select
import matplotlib.pyplot as plt
import seaborn as sns

class MolecularDockingValidator:
    """
    Automated molecular docking workflow for validating 
    network pharmacology predictions.
    
    Integrates protein preparation, ligand preparation, 
    docking, and result analysis.
    """
    
    def __init__(self, vina_executable='vina', obabel_executable='obabel'):
        """
        Parameters
        ----------
        vina_executable : str
            Path to AutoDock Vina executable
        obabel_executable : str
            Path to Open Babel executable
        """
        self.vina_exe = vina_executable
        self.obabel_exe = obabel_executable
        
        # Check executables
        self._check_dependencies()
    
    def _check_dependencies(self):
        """Check if required software is installed."""
        try:
            subprocess.run([self.vina_exe, '--version'], 
                         capture_output=True, check=True)
            print("✓ AutoDock Vina found")
        except:
            print("⚠️  AutoDock Vina not found. Install from: http://vina.scripps.edu/")
        
        try:
            subprocess.run([self.obabel_exe, '--version'], 
                         capture_output=True, check=True)
            print("✓ Open Babel found")
        except:
            print("⚠️  Open Babel not found. Install from: http://openbabel.org/")
    
    def prepare_protein(self, pdb_file, output_pdbqt, remove_waters=True,
                       add_hydrogens=True):
        """
        Prepare protein structure for docking.
        
        Parameters
        ----------
        pdb_file : str
            Input PDB file
        output_pdbqt : str
            Output PDBQT file for Vina
        remove_waters : bool
            Remove water molecules
        add_hydrogens : bool
            Add polar hydrogens
        
        Returns
        -------
        output_pdbqt : str
            Prepared protein file
        """
        print("\n" + "="*70)
        print("PROTEIN PREPARATION")
        print("="*70)
        
        print(f"\n📂 Input: {pdb_file}")
        print(f"📂 Output: {output_pdbqt}")
        
        # Load PDB
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure('protein', pdb_file)
        
        # Remove waters if requested
        if remove_waters:
            class NotWater(Select):
                def accept_residue(self, residue):
                    return residue.get_resname() != 'HOH'
            
            io = PDBIO()
            io.set_structure(structure)
            temp_pdb = pdb_file.replace('.pdb', '_nowat.pdb')
            io.save(temp_pdb, NotWater())
            print(f"  ✓ Removed water molecules")
            pdb_file = temp_pdb
        
        # Convert to PDBQT (add hydrogens, assign charges)
        cmd = [
            self.obabel_exe,
            pdb_file,
            '-O', output_pdbqt,
            '-xr',  # Remove all hydrogens first
        ]
        
        if add_hydrogens:
            cmd.extend(['-h'])  # Add polar hydrogens
        
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode == 0:
            print(f"  ✓ Converted to PDBQT format")
            print(f"  ✓ Added hydrogens: {add_hydrogens}")
        else:
            print(f"  ✗ Error: {result.stderr}")
            return None
        
        # Count atoms
        with open(output_pdbqt, 'r') as f:
            n_atoms = sum(1 for line in f if line.startswith('ATOM'))
        
        print(f"\n📊 Prepared protein:")
        print(f"  Atoms: {n_atoms}")
        
        print("\n" + "="*70)
        
        return output_pdbqt
    
    def prepare_ligand(self, smiles_or_file, output_pdbqt, ligand_name='ligand',
                      pH=7.4, minimize=True):
        """
        Prepare ligand for docking.
        
        Parameters
        ----------
        smiles_or_file : str
            SMILES string or SDF/MOL file
        output_pdbqt : str
            Output PDBQT file
        ligand_name : str
            Ligand identifier
        pH : float
            pH for protonation state
        minimize : bool
            Energy minimization
        
        Returns
        -------
        output_pdbqt : str
            Prepared ligand file
        """
        print("\n" + "="*70)
        print("LIGAND PREPARATION")
        print("="*70)
        
        print(f"\n📂 Ligand: {ligand_name}")
        
        # Check if input is SMILES or file
        if os.path.exists(smiles_or_file):
            # File input
            input_file = smiles_or_file
            print(f"  Input file: {input_file}")
        else:
            # SMILES input
            mol = Chem.MolFromSmiles(smiles_or_file)
            if mol is None:
                print(f"  ✗ Invalid SMILES: {smiles_or_file}")
                return None
            
            # Generate 3D coordinates
            mol = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, randomSeed=42)
            
            if minimize:
                AllChem.MMFFOptimizeMolecule(mol, maxIters=200)
                print(f"  ✓ Energy minimized")
            
            # Save to SDF
            input_file = f"{ligand_name}.sdf"
            writer = Chem.SDWriter(input_file)
            writer.write(mol)
            writer.close()
            
            print(f"  ✓ Generated 3D structure from SMILES")
            
            # Molecular properties
            mw = Descriptors.MolWt(mol)
            logp = Descriptors.MolLogP(mol)
            hbd = Descriptors.NumHDonors(mol)
            hba = Descriptors.NumHAcceptors(mol)
            rotatable = Descriptors.NumRotatableBonds(mol)
            
            print(f"\n  📊 Properties:")
            print(f"    MW: {mw:.1f} Da")
            print(f"    LogP: {logp:.2f}")
            print(f"    HBD: {hbd}")
            print(f"    HBA: {hba}")
            print(f"    Rotatable bonds: {rotatable}")
        
        # Convert to PDBQT
        cmd = [
            self.obabel_exe,
            input_file,
            '-O', output_pdbqt,
            '-h',  # Add hydrogens
            '--partialcharge', 'gasteiger',  # Assign partial charges
            '-p', str(pH)  # pH
        ]
        
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode == 0:
            print(f"\n  ✓ Converted to PDBQT (pH={pH})")
        else:
            print(f"  ✗ Error: {result.stderr}")
            return None
        
        print("\n" + "="*70)
        
        return output_pdbqt
    
    def run_docking(self, protein_pdbqt, ligand_pdbqt, output_pdbqt,
                   center, box_size, exhaustiveness=8, n_poses=9):
        """
        Run AutoDock Vina docking.
        
        Parameters
        ----------
        protein_pdbqt : str
            Prepared protein
        ligand_pdbqt : str
            Prepared ligand
        output_pdbqt : str
            Output docked poses
        center : tuple
            (x, y, z) coordinates of binding site center
        box_size : tuple
            (size_x, size_y, size_z) box dimensions in Å
        exhaustiveness : int
            Search thoroughness (default: 8, higher = slower but better)
        n_poses : int
            Number of output poses
        
        Returns
        -------
        results : dict
            Docking scores and poses
        """
        print("\n" + "="*70)
        print("MOLECULAR DOCKING")
        print("="*70)
        
        print(f"\n📂 Protein: {protein_pdbqt}")
        print(f"📂 Ligand: {ligand_pdbqt}")
        print(f"📂 Output: {output_pdbqt}")
        
        print(f"\n🎯 Binding site:")
        print(f"  Center: ({center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}) Å")
        print(f"  Box size: ({box_size[0]:.0f} × {box_size[1]:.0f} × {box_size[2]:.0f}) Å³")
        
        print(f"\n⚙️  Parameters:")
        print(f"  Exhaustiveness: {exhaustiveness}")
        print(f"  Output poses: {n_poses}")
        
        # Construct Vina command
        log_file = output_pdbqt.replace('.pdbqt', '_log.txt')
        
        cmd = [
            self.vina_exe,
            '--receptor', protein_pdbqt,
            '--ligand', ligand_pdbqt,
            '--center_x', str(center[0]),
            '--center_y', str(center[1]),
            '--center_z', str(center[2]),
            '--size_x', str(box_size[0]),
            '--size_y', str(box_size[1]),
            '--size_z', str(box_size[2]),
            '--exhaustiveness', str(exhaustiveness),
            '--num_modes', str(n_poses),
            '--out', output_pdbqt,
            '--log', log_file
        ]
        
        # Run docking
        print(f"\n🔄 Running AutoDock Vina...")
        result = subprocess.run(cmd, capture_output=True, text=True)
        
        if result.returncode != 0:
            print(f"✗ Docking failed: {result.stderr}")
            return None
        
        print(f"✓ Docking completed")
        
        # Parse results
        scores = self._parse_vina_log(log_file)
        
        print(f"\n🎯 Docking Results:")
        print(f"  {'Mode':<6} {'Affinity (kcal/mol)':<20} {'RMSD l.b.':<12} {'RMSD u.b.':<12}")
        print(f"  {'-'*6} {'-'*20} {'-'*12} {'-'*12}")
        
        for i, score in enumerate(scores[:5], 1):  # Show top 5
            affinity = score['affinity']
            rmsd_lb = score['rmsd_lb']
            rmsd_ub = score['rmsd_ub']
            
            print(f"  {i:<6} {affinity:<20.2f} {rmsd_lb:<12.3f} {rmsd_ub:<12.3f}")
        
        if len(scores) > 0:
            best_affinity = scores[0]['affinity']
            print(f"\n  ⭐ Best affinity: {best_affinity:.2f} kcal/mol")
            
            if best_affinity < -9:
                print(f"     ✓✓✓ Excellent (drug-like affinity)")
            elif best_affinity < -7:
                print(f"     ✓✓ Good (lead compound)")
            elif best_affinity < -5:
                print(f"     ✓ Moderate (hit compound)")
            else:
                print(f"     × Weak (unlikely binder)")
        
        print("\n" + "="*70)
        
        return {
            'scores': scores,
            'best_affinity': scores[0]['affinity'] if scores else None,
            'output_file': output_pdbqt,
            'log_file': log_file
        }
    
    def _parse_vina_log(self, log_file):
        """Parse AutoDock Vina log file for scores."""
        scores = []
        
        with open(log_file, 'r') as f:
            reading_scores = False
            for line in f:
                if 'mode |   affinity' in line:
                    reading_scores = True
                    next(f)  # Skip separator line
                    continue
                
                if reading_scores:
                    if line.strip() == '' or line.startswith('Writing'):
                        break
                    
                    parts = line.split()
                    if len(parts) >= 4:
                        try:
                            scores.append({
                                'mode': int(parts[0]),
                                'affinity': float(parts[1]),
                                'rmsd_lb': float(parts[2]),
                                'rmsd_ub': float(parts[3])
                            })
                        except:
                            continue
        
        return scores
    
    def analyze_interactions(self, protein_pdb, docked_ligand_pdbqt, 
                            cutoff_hbond=3.5, cutoff_hydrophobic=4.0):
        """
        Analyze protein-ligand interactions.
        
        Parameters
        ----------
        protein_pdb : str
            Protein structure
        docked_ligand_pdbqt : str
            Docked ligand poses
        cutoff_hbond : float
            Hydrogen bond distance cutoff (Å)
        cutoff_hydrophobic : float
            Hydrophobic contact cutoff (Å)
        
        Returns
        -------
        interactions : dict
            Hydrogen bonds, hydrophobic contacts, salt bridges
        """
        print("\n" + "="*70)
        print("INTERACTION ANALYSIS")
        print("="*70)
        
        # Load structures using MDAnalysis
        u_protein = mda.Universe(protein_pdb)
        u_ligand = mda.Universe(docked_ligand_pdbqt)
        
        # Combine
        u_complex = mda.Merge(u_protein.atoms, u_ligand.atoms)
        
        protein_atoms = u_complex.select_atoms('protein')
        ligand_atoms = u_complex.select_atoms('not protein')
        
        print(f"\n📊 Complex:")
        print(f"  Protein atoms: {len(protein_atoms)}")
        print(f"  Ligand atoms: {len(ligand_atoms)}")
        
        # Hydrogen bonds (simplified: O/N distance < 3.5 Å)
        hbonds = []
        
        protein_donors = protein_atoms.select_atoms('name N or name O')
        ligand_acceptors = ligand_atoms.select_atoms('name O or name N')
        
        for p_atom in protein_donors:
            for l_atom in ligand_acceptors:
                dist = np.linalg.norm(p_atom.position - l_atom.position)
                if dist < cutoff_hbond:
                    # Get residue info
                    resname = p_atom.residue.resname
                    resid = p_atom.residue.resid
                    
                    hbonds.append({
                        'protein_atom': f"{resname}{resid}:{p_atom.name}",
                        'ligand_atom': l_atom.name,
                        'distance': dist
                    })
        
        print(f"\n💧 Hydrogen Bonds (cutoff: {cutoff_hbond} Å):")
        if hbonds:
            for hb in hbonds[:10]:  # Show top 10
                print(f"  {hb['protein_atom']:<15} ↔ {hb['ligand_atom']:<10} ({hb['distance']:.2f} Å)")
        else:
            print(f"  None detected")
        
        # Hydrophobic contacts (C-C distance < 4.0 Å)
        hydrophobic = []
        
        protein_hydrophobic = protein_atoms.select_atoms('name C*')
        ligand_hydrophobic = ligand_atoms.select_atoms('name C*')
        
        for p_atom in protein_hydrophobic:
            for l_atom in ligand_hydrophobic:
                dist = np.linalg.norm(p_atom.position - l_atom.position)
                if dist < cutoff_hydrophobic:
                    resname = p_atom.residue.resname
                    resid = p_atom.residue.resid
                    
                    hydrophobic.append({
                        'protein_atom': f"{resname}{resid}:{p_atom.name}",
                        'ligand_atom': l_atom.name,
                        'distance': dist
                    })
        
        print(f"\n🔗 Hydrophobic Contacts (cutoff: {cutoff_hydrophobic} Å):")
        if hydrophobic:
            print(f"  Total contacts: {len(hydrophobic)}")
            # Group by residue
            residues = {}
            for hc in hydrophobic:
                res = hc['protein_atom'].split(':')[0]
                residues[res] = residues.get(res, 0) + 1
            
            print(f"  Top residues:")
            for res, count in sorted(residues.items(), key=lambda x: x[1], reverse=True)[:5]:
                print(f"    {res}: {count} contacts")
        else:
            print(f"  None detected")
        
        print("\n" + "="*70)
        
        return {
            'hydrogen_bonds': hbonds,
            'hydrophobic_contacts': hydrophobic,
            'n_hbonds': len(hbonds),
            'n_hydrophobic': len(hydrophobic)
        }
    
    def batch_docking(self, protein_pdbqt, ligand_smiles_dict, center, box_size,
                     output_dir='docking_results'):
        """
        Batch docking for multiple ligands.
        
        Parameters
        ----------
        protein_pdbqt : str
            Prepared protein
        ligand_smiles_dict : dict
            {ligand_name: SMILES_string}
        center : tuple
            Binding site center
        box_size : tuple
            Box dimensions
        output_dir : str
            Output directory
        
        Returns
        -------
        results_df : DataFrame
            Docking results summary
        """
        print("\n" + "="*70)
        print("BATCH DOCKING")
        print("="*70)
        
        print(f"\n📊 Ligands: {len(ligand_smiles_dict)}")
        print(f"📂 Output: {output_dir}")
        
        os.makedirs(output_dir, exist_ok=True)
        
        results = []
        
        for i, (name, smiles) in enumerate(ligand_smiles_dict.items(), 1):
            print(f"\n[{i}/{len(ligand_smiles_dict)}] Docking: {name}")
            
            # Prepare ligand
            ligand_pdbqt = os.path.join(output_dir, f"{name}_ligand.pdbqt")
            self.prepare_ligand(smiles, ligand_pdbqt, ligand_name=name)
            
            # Run docking
            output_pdbqt = os.path.join(output_dir, f"{name}_docked.pdbqt")
            docking_result = self.run_docking(
                protein_pdbqt, ligand_pdbqt, output_pdbqt,
                center, box_size
            )
            
            if docking_result and docking_result['scores']:
                best_score = docking_result['scores'][0]
                results.append({
                    'Ligand': name,
                    'SMILES': smiles,
                    'Affinity (kcal/mol)': best_score['affinity'],
                    'RMSD l.b.': best_score['rmsd_lb'],
                    'RMSD u.b.': best_score['rmsd_ub'],
                    'Output': output_pdbqt
                })
        
        results_df = pd.DataFrame(results)
        results_df = results_df.sort_values('Affinity (kcal/mol)')
        
        # Save results
        csv_file = os.path.join(output_dir, 'batch_docking_results.csv')
        results_df.to_csv(csv_file, index=False)
        
        print(f"\n✓ Batch docking completed")
        print(f"✓ Results saved: {csv_file}")
        
        return results_df

# Example usage
print("\n" + "="*70)
print("EXAMPLE: VALIDATING NETWORK PREDICTIONS VIA DOCKING")
print("="*70)

# Initialize validator
docker = MolecularDockingValidator()

# Example: Network pharmacology predicted EGFR inhibitors
# (Simulate with known drugs)
predicted_compounds = {
    'Gefitinib': 'COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1',
    'Erlotinib': 'C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1',
    'Lapatinib': 'CS(=O)(=O)CCNCc1ccc(-c2ccc3ncnc(Nc4ccc(OCc5cccc(F)c5)c(Cl)c4)c3c2)o1'
}

# Note: In practice, you would:
# 1. Download EGFR structure from PDB (e.g., 1M17)
# 2. Prepare protein with docker.prepare_protein()
# 3. Define binding site from co-crystallized ligand
# 4. Run batch docking

print("\n📋 Network pharmacology predictions:")
print(f"  Target: EGFR (PDB: 1M17)")
print(f"  Predicted inhibitors: {len(predicted_compounds)}")
for name in predicted_compounds:
    print(f"    - {name}")

print("\n💡 Docking workflow:")
print("  1. Prepare EGFR structure (remove waters, add hydrogens)")
print("  2. Define ATP binding pocket (from crystal structure)")
print("  3. Dock predicted compounds")
print("  4. Rank by binding affinity")
print("  5. Analyze protein-ligand interactions")
print("  6. Select top candidates for experimental validation")

print("\n✓ This validates network predictions structurally")
print("✓ Filters false positives before in vitro experiments")
