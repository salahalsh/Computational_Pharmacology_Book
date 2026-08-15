# Computational Pharmacology in Network Pharmacology: Code Repository

Companion code repository for the book *Computational Pharmacology in Network Pharmacology* (Salah A. Alshehade), a single 21-chapter work in five parts. Every runnable code listing referenced in the book text lives here, one file per listing, organized by chapter to mirror the book's own structure.

**549 files, ~30,848 lines** across Python (373), R (110), Shell (55), YAML (4), Template (Markdown) (3), bibtex (2), Dockerfile (1), Groovy (1).

## How this repository is organized

```
vol1/                     Chapters 1-9 (Foundations, Tools, and Methodologies) - a working-
                           directory split only, not a book-structure division
  ch04_.../                One folder per chapter, numbered to match the book
    README.md              Index of every file in this chapter, with book section refs
    s4_2_....py             One file per code listing; filename starts with its
                            book section number (e.g. s4_2 = Section 4.2)
vol2/                     Chapters 10-21 (Applications, Case Studies, and Clinical
                           Translation) - likewise a working-directory split only
  ch12_.../
    ...
```

Every extracted file carries a header comment naming its exact book chapter, section trail, and source markdown file - so you can always trace a listing back to where it's discussed in the text, and vice versa (the book cites the corresponding file path for each listing it no longer reproduces in full).

## Chapter groups

| Group | Chapters with code | Files |
|---|---|---|
| [Chapters 1-9: Foundations, Tools, and Methodologies](./vol1/README.md) | 6 | 307 |
| [Chapters 10-21: Applications, Case Studies, and Clinical Translation](./vol2/README.md) | 11 | 242 |

## Full chapter index

| # | Chapter | Files |
|---|---|---|
| 4 | [Data Sources and Network Construction](./vol1/ch04_data_sources_and_network_construction/README.md) | 111 |
| 5 | [AI and Foundation Models in Network Pharmacology](./vol1/ch05_ai_and_foundation_models_in_network_phar/README.md) | 72 |
| 6 | [Network Analysis Techniques](./vol1/ch06_network_analysis_techniques/README.md) | 41 |
| 7 | [Spatial and Multi-Modal Network Analysis](./vol1/ch07_spatial_and_multi_modal_network_analysis/README.md) | 51 |
| 8 | [Causal Network Inference](./vol1/ch08_causal_network_inference/README.md) | 21 |
| 9 | [Validation and Experimental Design](./vol1/ch09_validation_and_experimental_design/README.md) | 11 |
| 10 | [Step-by-Step Methodology for Network Pharmacology Research](./vol2/ch10_step_by_step_methodology_for_network_pha/README.md) | 159 |
| 12 | [Metabolic Diseases: MAFLD](./vol2/ch12_metabolic_diseases_mafld/README.md) | 29 |
| 13 | [Cancer Systems Pharmacology](./vol2/ch13_cancer_systems_pharmacology/README.md) | 6 |
| 14 | [Immunotherapy and Immune Networks](./vol2/ch14_immunotherapy_and_immune_networks/README.md) | 6 |
| 15 | [Precision Medicine and Patient-Specific Networks](./vol2/ch15_precision_medicine_and_patient_specific/README.md) | 6 |
| 16 | [Real-World Evidence and Clinical Integration](./vol2/ch16_real_world_evidence_and_clinical_integra/README.md) | 6 |
| 17 | [Ethical and Technical Challenges](./vol2/ch17_ethical_and_technical_challenges/README.md) | 6 |
| 18 | [Regulatory Science and Clinical Translation](./vol2/ch18_regulatory_science_and_clinical_translat/README.md) | 6 |
| 19 | [Interdisciplinary Collaboration](./vol2/ch19_interdisciplinary_collaboration/README.md) | 6 |
| 20 | [Educational Frameworks and Curriculum Development](./vol2/ch20_educational_frameworks_and_curriculum_de/README.md) | 6 |
| 21 | [Future Horizons](./vol2/ch21_future_horizons/README.md) | 6 |

## Using this code

This is teaching code extracted directly from the book's prose to keep the printed/digital text readable. It is written to illustrate a method, not as a maintained software package:

- File paths, database credentials, and input data referenced in the code are placeholders from the book's worked examples - replace them with your own.
- Python listings generally assume the standard scientific-Python stack (`networkx`, `pandas`, `numpy`, `scikit-learn`, `scipy`) plus domain packages named in each file's imports (e.g. `powerlaw`, `python-louvain`, `goatools`); install what a given file imports.
- R listings assume Bioconductor/CRAN packages named in their `library()` calls.
- Some chapters' `README.md` also link Markdown templates (JOSS paper templates, reporting-checklist templates) rather than executable code - these are marked accordingly in that chapter's file table.

## Citing this repository

If you reuse code from here, please cite the book itself; each file's header comment gives the exact chapter and section to reference.
