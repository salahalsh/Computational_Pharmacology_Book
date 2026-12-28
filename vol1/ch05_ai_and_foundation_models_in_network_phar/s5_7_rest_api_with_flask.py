# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.7 Practical Tutorial: Graph Neural Networks for Drug-Protein Networks > 5.7.10 Deployment and Production Considerations > REST API with Flask
# Source file: section_5_7_practical_tutorial_gnn_drug_protein.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

from flask import Flask, request, jsonify

app = Flask(__name__)

# Load model at startup
device = torch.device('cpu')  # Use CPU for deployment
model = load_model_for_inference('production_model.pt', device)

@app.route('/predict', methods=['POST'])
def predict():
    """
    API endpoint for drug-protein affinity prediction.
    
    Request JSON:
    {
        "smiles": "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O",
        "protein_sequence": "MENFQKVEKIGEGTYGVVYK..."
    }
    
    Response JSON:
    {
        "affinity": 7.52,
        "binding_category": "strong"
    }
    """
    data = request.json
    
    smiles = data.get('smiles')
    protein_seq = data.get('protein_sequence')
    
    if not smiles or not protein_seq:
        return jsonify({'error': 'Missing smiles or protein_sequence'}), 400
    
    # Predict
    affinity = predict_affinity(model, smiles, protein_seq, device)
    
    if affinity is None:
        return jsonify({'error': 'Invalid SMILES'}), 400
    
    # Categorize binding strength
    if affinity > 7.0:
        category = "strong"
    elif affinity > 5.5:
        category = "moderate"
    else:
        category = "weak"
    
    return jsonify({
        'affinity': round(affinity, 2),
        'binding_category': category
    })

if __name__ == '__main__':
    app.run(host='0.0.0.0', port=5000)
