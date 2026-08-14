# Chapter 8: Causal Network Inference

Code extracted from Volume 1 of *Computational Pharmacology in Network Pharmacology*. 21 file(s), covering 6 source section(s) of the chapter.

| File | Language | Book section | Lines |
|---|---|---|---|
| [`s8_1_implementation_1_visualizing_corre.py`](./s8_1_implementation_1_visualizing_corre.py) | Python | 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 1: Visualizing Correlation vs. Causation | 144 |
| [`s8_1_implementation_2_testing_for_confo.py`](./s8_1_implementation_2_testing_for_confo.py) | Python | 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 2: Testing for Confounding | 120 |
| [`s8_1_implementation_3_simulating_simpso.py`](./s8_1_implementation_3_simulating_simpso.py) | Python | 8.1 Correlation vs. Causation in Biological Networks > 8.1.5 Python Implementations: Detecting Confounding > Implementation 3: Simulating Simpson's Paradox | 105 |
| [`s8_2_implementation_1_univariate_grange.py`](./s8_2_implementation_1_univariate_grange.py) | Python | 8.2 Methods for Causal Discovery > 8.2.2 Python Implementation: Granger Causality > Implementation 1: Univariate Granger Causality Test | 156 |
| [`s8_2_implementation_2_pairwise_granger.py`](./s8_2_implementation_2_pairwise_granger.py) | Python | 8.2 Methods for Causal Discovery > 8.2.2 Python Implementation: Granger Causality > Implementation 2: Pairwise Granger Causality Network | 163 |
| [`s8_2_implementation_3_learning_bayesian.py`](./s8_2_implementation_3_learning_bayesian.py) | Python | 8.2 Methods for Causal Discovery > 8.2.4 Python Implementation: Bayesian Networks > Implementation 3: Learning Bayesian Network Structure | 222 |
| [`s8_2_implementation_4_path_analysis_for.py`](./s8_2_implementation_4_path_analysis_for.py) | Python | 8.2 Methods for Causal Discovery > 8.2.6 Python Implementation: Structural Equation Modeling > Implementation 4: Path Analysis for Mediation | 171 |
| [`s8_2_implementation_5_two_stage_least_s.py`](./s8_2_implementation_5_two_stage_least_s.py) | Python | 8.2 Methods for Causal Discovery > 8.2.8 Python Implementation: Instrumental Variables > Implementation 5: Two-Stage Least Squares (2SLS) | 225 |
| [`s8_3_implementation_1_analyzing_pooled.py`](./s8_3_implementation_1_analyzing_pooled.py) | Python | 8.3 Interventional Data Integration > 8.3.2 Python Implementation: CRISPR Screen Analysis > Implementation 1: Analyzing Pooled CRISPR Screen Data | 228 |
| [`s8_3_implementation_2_single_cell_pertu.py`](./s8_3_implementation_2_single_cell_pertu.py) | Python | 8.3 Interventional Data Integration > 8.3.2 Python Implementation: CRISPR Screen Analysis > Implementation 2: Single-Cell Perturbation Analysis (Perturb-seq) | 247 |
| [`s8_3_implementation_3_dose_response_cur.py`](./s8_3_implementation_3_dose_response_cur.py) | Python | 8.3 Interventional Data Integration > 8.3.4 Python Implementation: Drug Perturbation Analysis > Implementation 3: Dose-Response Curve Fitting | 206 |
| [`s8_3_methods_for_integration.py`](./s8_3_methods_for_integration.py) | Python | 8.3 Interventional Data Integration > 8.3.5 Integration with Network Inference > Methods for Integration | 54 |
| [`s8_3_methods_for_integration_02.py`](./s8_3_methods_for_integration_02.py) | Python | 8.3 Interventional Data Integration > 8.3.5 Integration with Network Inference > Methods for Integration | 70 |
| [`s8_4_845_python_implementation_uplift_m.py`](./s8_4_845_python_implementation_uplift_m.py) | Python | 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.5 Python Implementation: Uplift Modeling | 242 |
| [`s8_4_implementation_1_s_learner_and_t_l.py`](./s8_4_implementation_1_s_learner_and_t_l.py) | Python | 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.3 Python Implementation: ITE and CATE Estimation > Implementation 1: S-Learner and T-Learner | 344 |
| [`s8_4_implementation_2_cate_estimation_a.py`](./s8_4_implementation_2_cate_estimation_a.py) | Python | 8.4 Counterfactual Reasoning and Personalized Predictions > 8.4.3 Python Implementation: ITE and CATE Estimation > Implementation 2: CATE Estimation and Treatment Recommendations | 222 |
| [`s8_5_857_python_implementation_colocali.py`](./s8_5_857_python_implementation_colocali.py) | Python | 8.5 Mendelian Randomization for Drug Target Validation > 8.5.7 Python Implementation: Colocalization Analysis | 156 |
| [`s8_5_implementation_1_ivw_mr_egger_weig.py`](./s8_5_implementation_1_ivw_mr_egger_weig.py) | Python | 8.5 Mendelian Randomization for Drug Target Validation > 8.5.5 Python Implementation: Two-Sample MR Analysis > Implementation 1: IVW, MR-Egger, Weighted Median | 487 |
| [`s8_6_implementation_1_e_value_for_unmea.py`](./s8_6_implementation_1_e_value_for_unmea.py) | Python | 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 1: E-value for Unmeasured Confounding | 127 |
| [`s8_6_implementation_2_instrumental_vari.py`](./s8_6_implementation_2_instrumental_vari.py) | Python | 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 2: Instrumental Variable Strength (F-statistic) | 91 |
| [`s8_6_implementation_3_leave_one_out_for.py`](./s8_6_implementation_3_leave_one_out_for.py) | Python | 8.6 Causal Inference Limitations and Best Practices > 8.6.4 Python Implementation: Sensitivity Analyses > Implementation 3: Leave-One-Out for Influential Outliers | 142 |

> Code here is illustrative teaching material extracted directly from the book's text. Each file's header comment records the exact book section it came from. Paths, credentials, and data files referenced in the code are placeholders - adapt them before running.

[← Back to repository index](../../README.md)
