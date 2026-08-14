<!--
Source: Computational Pharmacology in Network Pharmacology (book)
Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
Section: 10.7 Reporting and Publication > 10.7.3 Step 21: Supplementary Material Preparation > 21.2 Extended Methods Template
Source file: chapter_10_section_7_reporting_publication.md

Illustrative teaching code extracted from the book. Adapt file paths,
package installs, and data inputs before running standalone.
-->

# Supplementary Methods

## 1. Computational Methods

### 1.1 Compound Preparation
Structures obtained from PubChem (CID: XXXXX) and converted to 3D 
conformers using RDKit v2023.03.1:
- Force field: MMFF94
- Max iterations: 1000
- Convergence: 1e-6

### 1.2 Target Prediction
Three complementary tools:

**SwissTargetPrediction:**
- Probability cutoff: >0.5
- Maximum targets: 100

**SEA:**
- Database: ChEMBL v33
- Tanimoto threshold: >0.57
- E-value cutoff: <1e-10

**Consensus:** Targets predicted by ≥2 methods retained.

### 1.3 Statistical Analysis
Python 3.11 with:
- SciPy v1.11.0
- Statsmodels v0.14.0
- FDR control: Benjamini-Hochberg (α=0.05)

## 2. Experimental Methods

### 2.1 Cell Culture
HepG2 cells (ATCC HB-8065):
- Medium: DMEM + 10% FBS
- Incubation: 37°C, 5% CO₂
- Authentication: STR profiling (Jan 2025)
- Mycoplasma: Negative (monthly testing)

### 2.2 Western Blot
**Antibodies:**
- p-AMPK (Thr172): Cell Signaling #2535 (1:1000)
- Total AMPK: Cell Signaling #5831 (1:1000)  
- β-actin: Cell Signaling #4970 (1:5000)

**Detection:**
- ECL: SuperSignal West Pico
- Imaging: ChemiDoc MP (Bio-Rad)
- Quantification: Image Lab v6.1
