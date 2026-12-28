# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 9: Validation and Experimental Design
# Section: 9.2 Molecular Docking and Binding Affinity Prediction > 9.2.5 Python Implementation: Docking Validation
# Source file: section_9_2_molecular_docking.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

class DockingValidator:
    """
    Validate docking predictions via re-docking and enrichment studies.
    """
    
    def __init__(self, docker):
        """
        Parameters
        ----------
        docker : MolecularDockingValidator
            Docking workflow object
        """
        self.docker = docker
    
    def redocking_validation(self, protein_pdbqt, crystal_ligand_pdbqt,
                            center, box_size, rmsd_threshold=2.0):
        """
        Validate docking by reproducing crystal structure pose.
        
        Parameters
        ----------
        protein_pdbqt : str
            Prepared protein
        crystal_ligand_pdbqt : str
            Co-crystallized ligand
        center : tuple
            Binding site center
        box_size : tuple
            Grid box size
        rmsd_threshold : float
            Success threshold (Å)
        
        Returns
        -------
        validation : dict
            Re-docking RMSD and success status
        """
        print("\n" + "="*70)
        print("RE-DOCKING VALIDATION")
        print("="*70)
        
        print(f"\n📊 Validating docking protocol...")
        print(f"  RMSD threshold: {rmsd_threshold} Å")
        
        # Dock crystal ligand
        output_pdbqt = crystal_ligand_pdbqt.replace('.pdbqt', '_redocked.pdbqt')
        
        docking_result = self.docker.run_docking(
            protein_pdbqt, crystal_ligand_pdbqt, output_pdbqt,
            center, box_size
        )
        
        if not docking_result:
            return {'success': False, 'error': 'Docking failed'}
        
        # Calculate RMSD between crystal and docked poses
        rmsd = self._calculate_rmsd(crystal_ligand_pdbqt, output_pdbqt)
        
        success = rmsd < rmsd_threshold
        
        print(f"\n🎯 Re-docking Results:")
        print(f"  Best pose RMSD: {rmsd:.2f} Å")
        print(f"  Best affinity: {docking_result['best_affinity']:.2f} kcal/mol")
        
        if success:
            print(f"  ✓✓✓ PASSED (RMSD < {rmsd_threshold} Å)")
            print(f"  → Docking protocol validated")
        else:
            print(f"  ✗✗✗ FAILED (RMSD >= {rmsd_threshold} Å)")
            print(f"  → Docking protocol unreliable")
            print(f"  → Adjust parameters or use different software")
        
        print("\n" + "="*70)
        
        return {
            'success': success,
            'rmsd': rmsd,
            'affinity': docking_result['best_affinity'],
            'threshold': rmsd_threshold
        }
    
    def _calculate_rmsd(self, ref_pdbqt, docked_pdbqt):
        """Calculate RMSD between reference and docked ligand poses.

        Caveat: this simple RMSD assumes the two poses have identical atom
        ordering and applies no symmetry correction. For molecules with
        symmetric groups (e.g. equivalent aromatic atoms, terminal -NH2/-COO-),
        use a symmetry-aware RMSD (e.g. spyrmsd / OpenBabel obrms) instead, or
        the RMSD < 2 A pass/fail criterion may be misleading.
        """
        # Load structures
        u_ref = mda.Universe(ref_pdbqt)
        u_docked = mda.Universe(docked_pdbqt)
        
        # Select first model (best pose)
        ref_atoms = u_ref.select_atoms('all')
        docked_atoms = u_docked.select_atoms('all')
        
        # Calculate RMSD (heavy atoms only)
        rmsd = np.sqrt(np.mean((ref_atoms.positions - docked_atoms.positions)**2))
        
        return rmsd
    
    def enrichment_analysis(self, protein_pdbqt, actives_smiles, decoys_smiles,
                           center, box_size, top_percent=0.01):
        """
        Enrichment study: distinguish actives from decoys.
        
        Parameters
        ----------
        protein_pdbqt : str
            Prepared protein
        actives_smiles : dict
            {name: SMILES} for active compounds
        decoys_smiles : dict
            {name: SMILES} for decoy compounds
        center : tuple
            Binding site
        box_size : tuple
            Grid box
        top_percent : float
            Top percentage for enrichment factor
        
        Returns
        -------
        results : dict
            ROC-AUC, EF, and screening performance
        """
        print("\n" + "="*70)
        print("ENRICHMENT ANALYSIS")
        print("="*70)
        
        print(f"\n📊 Dataset:")
        print(f"  Actives: {len(actives_smiles)}")
        print(f"  Decoys: {len(decoys_smiles)}")
        print(f"  Total: {len(actives_smiles) + len(decoys_smiles)}")
        
        # Combine datasets
        all_compounds = {}
        labels = {}
        
        for name, smiles in actives_smiles.items():
            all_compounds[name] = smiles
            labels[name] = 1  # Active
        
        for name, smiles in decoys_smiles.items():
            all_compounds[name] = smiles
            labels[name] = 0  # Decoy
        
        # Batch docking
        print(f"\n🔄 Docking all compounds...")
        results_df = self.docker.batch_docking(
            protein_pdbqt, all_compounds, center, box_size
        )
        
        # Add labels
        results_df['Label'] = results_df['Ligand'].map(labels)
        
        # Rank by affinity (lower = better)
        results_df = results_df.sort_values('Affinity (kcal/mol)')
        results_df['Rank'] = range(1, len(results_df) + 1)
        
        # Compute ROC-AUC
        from sklearn.metrics import roc_auc_score, roc_curve
        
        # Invert affinities for ROC (higher score = better)
        scores = -results_df['Affinity (kcal/mol)'].values
        y_true = results_df['Label'].values
        
        roc_auc = roc_auc_score(y_true, scores)
        
        # Enrichment Factor
        top_n = int(len(results_df) * top_percent)
        top_compounds = results_df.head(top_n)
        
        actives_in_top = top_compounds['Label'].sum()
        total_actives = results_df['Label'].sum()
        
        ef = (actives_in_top / top_n) / (total_actives / len(results_df))
        
        print(f"\n🎯 Enrichment Results:")
        print(f"  ROC-AUC: {roc_auc:.3f}")
        print(f"  EF_{top_percent*100:.1f}%: {ef:.2f}x")
        print(f"  Actives in top {top_percent*100:.1f}%: {actives_in_top}/{total_actives}")
        
        if roc_auc > 0.8:
            print(f"  ✓✓✓ Excellent discrimination (AUC > 0.8)")
        elif roc_auc > 0.7:
            print(f"  ✓✓ Good discrimination (AUC > 0.7)")
        elif roc_auc > 0.6:
            print(f"  ✓ Moderate discrimination (AUC > 0.6)")
        else:
            print(f"  × Poor discrimination (AUC < 0.6)")
        
        # Plot ROC curve
        fpr, tpr, _ = roc_curve(y_true, scores)
        
        plt.figure(figsize=(8, 6))
        plt.plot(fpr, tpr, 'b-', linewidth=2, label=f'ROC (AUC={roc_auc:.3f})')
        plt.plot([0,1], [0,1], 'k--', label='Random')
        plt.xlabel('False Positive Rate', fontweight='bold', fontsize=12)
        plt.ylabel('True Positive Rate', fontweight='bold', fontsize=12)
        plt.title('Enrichment: Docking Score vs. Activity', fontweight='bold', fontsize=14)
        plt.legend()
        plt.grid(alpha=0.3)
        plt.tight_layout()
        plt.show()
        
        print("\n" + "="*70)
        
        return {
            'roc_auc': roc_auc,
            'enrichment_factor': ef,
            'actives_in_top': actives_in_top,
            'total_actives': total_actives,
            'top_percent': top_percent,
            'results_df': results_df
        }

# Example validation
print("\n" + "="*70)
print("EXAMPLE: DOCKING VALIDATION WORKFLOW")
print("="*70)

print("\n📋 Validation Strategy:")
print("  1. Re-docking: Reproduce crystal structure pose")
print("  2. Enrichment: Distinguish actives from decoys")
print("  3. Consensus: Multiple docking programs")

print("\n💡 Best Practices:")
print("  ✓ Always validate docking protocol via re-docking")
print("  ✓ Use enrichment studies for virtual screening")
print("  ✓ Combine multiple scoring functions (consensus)")
print("  ✓ Experimental validation of top predictions")
print("  ✓ Report docking parameters transparently")
