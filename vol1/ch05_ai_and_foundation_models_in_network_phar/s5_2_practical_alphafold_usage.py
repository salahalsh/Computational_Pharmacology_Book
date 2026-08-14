# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.2 Protein Structure Prediction and Networks > 5.2.1 AlphaFold2 and AlphaFold3: Architecture and Capabilities > Practical AlphaFold Usage
# Source file: section_5_2_protein_structure.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Using ColabFold (streamlined AlphaFold2 interface)
# Run in Google Colab or local environment with GPU

from colabfold.batch import get_queries, run
from colabfold.download import default_data_dir
from pathlib import Path

# Define protein sequence
sequence = "MKFLVNVA..."  # Your target protein sequence
query_name = "MyProtein"

# Run prediction
queries = [(query_name, sequence)]
results_dir = Path("./alphafold_results")
results_dir.mkdir(exist_ok=True)

# Run AlphaFold2 via ColabFold
run(
    queries=queries,
    result_dir=str(results_dir),
    num_models=5,  # Generate 5 models
    num_recycles=3,  # 3 iterations of structure refinement
    model_type="alphafold2_ptm",  # Use pTM-scored models
    amber_relax=True,  # Energy minimization with AMBER
)

# Load predicted structure
import py3Dmol
from Bio.PDB import PDBParser

parser = PDBParser()
structure = parser.get_structure("protein", f"{results_dir}/{query_name}_relaxed_rank_001.pdb")

# Visualize with confidence coloring (pLDDT)
view = py3Dmol.view(width=800, height=600)
view.addModel(open(f"{results_dir}/{query_name}_relaxed_rank_001.pdb").read(), "pdb")
view.setStyle({"cartoon": {"colorscheme": "pLDDT"}})  # pLDDT coloring
view.zoomTo()
view.show()

# Check confidence
import json
with open(f"{results_dir}/{query_name}_scores_rank_001.json") as f:
    scores = json.load(f)
    print(f"Mean pLDDT: {scores['plddt'].mean():.2f}")
    print(f"pTM: {scores['ptm']:.2f}")
