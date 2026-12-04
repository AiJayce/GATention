# Benchmark

Notebook: [`trans2prot_benchmark_pilot.ipynb`](trans2prot_benchmark_pilot.ipynb)

GATention is compared with eight T2Pdecoder-family models on the same data, the same splits and the same evaluation function.

## 2-1. Compared Models

| Source | Model | Description |
|---|---|---|
| T2Pdecoder paper (Lucienxy/T2Pdecoder V1.0.0) | **T2Pdecoder (paper)** | Paper recipe (CLIP pre-training → BN-VAE) retrained on each split's Train set |
| T2Pdecoder mechanism study | **M0 T2Pdecoder** | Released pan-cancer CLIP encoders (frozen) + BN-VAE decoder fitted on Train |
| | **M1 control** | M0 + per-protein Ridge that corrects the M0 residual with the cognate RNA |
| | **M2-H1** | M1 + RNA × TEDD translation priors (TE, TE IQR, TR, EVI) |
| | **M3-H3** | M1 + translation machinery scores (ribosome RPL/RPS, initiation EIF, elongation EEF) and RNA × score |
| | **M4-H6** | M1 + POSTAR3 RBP binding score |
| | **M5-ALL** | M1 + H1 + H3 + TE × H3 + H6 (15 features) |
| | **M6-MLP** | Per-protein MLP (8 → 32 → 1) on the M3-H3 features |
| This work | **GATention** | GAT gene graph → Leiden modules → module kernels (RNA + cell-specific GAT view) + GAT module attention → kernel ridge |

## 2-2. Fair Comparison Setup

### Dataset

| Attribute | Description |
|---|---|
| RNA | 923 cell lines × 36,366 genes, log2(TPM + 1) |
| Protein | 300 protein z-scores with no missing values and high variance |
| Cognate RNA | All 300 proteins have their own gene in the RNA matrix |
| Tissues | 28 |
| Source | Pilot matrices built from the Sanger Cell Model Passports RNA-seq and proteomics |

### Splits

| Split | Train | Test | Description |
|---|---|---|---|
| `random` | 738 | 185 | Random 20% holdout, seed 42 |
| `leave_tissue_out` | 662 | 261 | Whole tissues held out, seed 42 (Adrenal Gland, Esophagus, Haematopoietic and Lymphoid, Large Intestine, Small Intestine, Thyroid) |
| `notebook_tvt` | 644 | 133 | Proteomics Train / Test cell lines of the GATention notebook (Validation unused) |
| Tissue seeds 1–8 | – | 119–370 | 8 extra `GroupShuffleSplit` tissue holdouts (2-5) |

The `random` and `leave_tissue_out` test sets were checked to be identical to the pilot's own test sets.

### Evaluation

- **Primary metric:** median of the per-protein Spearman ρ on test cell lines (the same primary metric as the mechanism study).
- **Other metrics:** per-protein Pearson, pooled MSE, RMSE, MAE and R². Only proteins with ≥ 8 test observations are scored.
- **Training scope:** every model is fitted on each split's Train cell lines only. Standardisation, hyperparameter selection and early stopping also stay inside Train.

### Model-specific Settings

| Model | Settings |
|---|---|
| T2Pdecoder (paper) | Original `src/model.py`; CLIP 100 epochs (batch 68, lr 5e-4); BN-VAE 200 epochs (batch 184, lr 5e-4, KLD weight 1); best epoch by a 10% inner holdout. Of the 18,860 input genes, 18,476 are in the pilot RNA; missing genes are set to 0 after z-scoring as in the original `process.py` |
| M0–M6 | Model definitions and selection rules of the mechanism study. Train is split 85 / 15% (seed 20261016); the 15% plays the role of the study's validation set (M0 epoch, Ridge α from 1e-4 to 1e3, MLP early stopping with patience 15) |
| GATention | GAT graph and modules from the GATention notebook (`gat_grn_model.pt`, `gat_grn_modules.tsv`, `gat_grn_edges.tsv`); 337 kernel blocks (336 Leiden modules + one block for genes outside the graph); β by tissue-grouped 4-fold CV and shared settings by tissue-grouped 5-fold CV inside Train |

---

## 2-3. Results on the Three Splits

<img src="figures/benchmark_model_comparison.png" width="100%" alt="Model comparison" />

| Rank | Model | random | leave_tissue_out | notebook_tvt | Mean of 3 | Mean MSE |
|:---:|---|---|---|---|---|---|
| **1** | **GATention** | **0.676** | **0.607** | **0.644** | **0.643** | **0.578** |
| 2 | M5-ALL | 0.486 | 0.459 | 0.483 | 0.476 | 0.745 |
| 3 | M6-MLP | 0.475 | 0.440 | 0.487 | 0.467 | 0.756 |
| 4 | M3-H3 | 0.465 | 0.431 | 0.489 | 0.462 | 0.763 |
| 5 | T2Pdecoder (paper) | 0.521 | 0.287 | 0.505 | 0.438 | 0.865 |
| 6 | M4-H6 | 0.444 | 0.421 | 0.418 | 0.428 | 0.790 |
| 7 | M1 control | 0.386 | 0.386 | 0.394 | 0.389 | 0.830 |
| 8 | M2-H1 | 0.386 | 0.386 | 0.393 | 0.389 | 0.830 |
| 9 | M0 T2Pdecoder | 0.203 | 0.234 | 0.185 | 0.207 | 1.106 |

Values are median per-protein Spearman ρ (300 proteins). MSE is in protein z-score² units (lower is better).

### Per-protein Comparison

<img src="figures/benchmark_paired_vs_best_other.png" width="100%" alt="Per-protein comparison with the strongest other model" />

- Against the strongest other model (M5-ALL), GATention is better for 95–100% of proteins, depending on the split. Paired Wilcoxon p-values are all close to 0.
- Median per-protein gain over T2Pdecoder (paper): +0.131 (random), +0.289 (leave_tissue_out), +0.118 (notebook_tvt).

### Observed vs Predicted

<img src="figures/benchmark_observed_vs_predicted.png" width="100%" alt="Observed vs predicted, random split" />

Test-set density on the `random` split for T2Pdecoder (paper), M5-ALL and GATention, on the same scale.

---

## 2-4. Eight Extra Held-out-tissue Splits

A single `leave_tissue_out` split depends heavily on which tissues happen to be held out. Eight more tissue-grouped splits (seeds 1–8, 20% test) were therefore run for all nine models.

<img src="figures/benchmark_tissue_seeds.png" width="90%" alt="Held-out tissue splits" />

| Model | Mean ρ | SD ρ | GATention wins (of 8) | Mean pooled MSE |
|---|---|---|---|---|
| **GATention** | **0.585** | **0.014** | – | **0.694** |
| M5-ALL | 0.415 | 0.062 | 8 | 1.643 |
| M4-H6 | 0.409 | 0.064 | 8 | 0.897 |
| M3-H3 | 0.399 | 0.049 | 8 | 1.771 |
| M6-MLP | 0.398 | 0.047 | 8 | 2.014 |
| T2Pdecoder (paper) | 0.393 | 0.047 | 8 | 0.941 |
| M1 control | 0.385 | 0.050 | 8 | 0.927 |
| M2-H1 | 0.382 | 0.058 | 8 | 0.929 |
| M0 T2Pdecoder | 0.187 | 0.078 | 8 | 1.230 |

- GATention wins all 8 splits against all 8 models.
- Its SD across splits (0.014) is 3–5 times smaller than that of the other models (0.047–0.078).
- On seed 5 (147 test lines), every other model drops sharply (M0 0.013, M1–M6 0.25–0.30), while GATention stays at 0.561.

---

## 2-5. Which Modules Drive GATention

<img src="figures/benchmark_module_attribution.png" width="100%" alt="Module attribution" />

Because the prediction is a sum of module contributions, each module's share of the prediction variance across test cell lines can be measured.

| Module | Genes | Mean share | Lead proteins |
|---|---|---|---|
| module 3 | 431 | 4.6% | GOLGA2, RPL9, RPS3A |
| module 20 | 254 | 4.0% | YWHAH, PARP1, STMN1 |
| module 120 | 105 | 3.4% | RPS3, RPL7, RACK1 |
| module 19 | 254 | 2.8% | MRPL4, COX5B, PTBP1 |
| module 58 | 172 | 2.7% | CFL1, STIP1, UBE2N |
| module 13 | 275 | 2.7% | PSMC3, EIF2S1, OPA1 |
| module 15 | 267 | 1.8% | VDAC1, ETF1, EIF4B |

- Learned β prefers modules reached through **2-hop** GAT paths on every split (+0.15 to +0.43).
- Ribosome (module 120, module 5) and translation initiation / termination modules (module 13, module 15) contribute strongly. This matches why the hand-made translation machinery score of M3-H3 helped; GATention finds such axes from the data and weights them per protein.
- No single module dominates (maximum 4.6%).

---

## 2-6. Interpretation of the Comparison Models

| Model | Interpretation |
|---|---|
| T2Pdecoder (paper) | Better than M0–M6 when the test tissues are seen in training (random 0.521, notebook_tvt 0.505), but drops when whole tissues are held out (0.287; 8 extra splits 0.393). The CLIP embedding appears to carry much tissue identity, which does not transfer to unseen tissues |
| M0 | Lowest (ρ ≈ 0.2). The released encoder was trained on CPTAC tumours with a 5,738-protein panel; only 280 pilot proteins overlap and the rest are filled with 0 |
| M1 | Adding the cognate RNA raises ρ from 0.2 to 0.39: the cognate RNA is the strongest single signal |
| M2-H1 | Same as M1. TEDD values are constant per protein, so RNA × TEDD is almost collinear with RNA (as in the original study) |
| M3-H3 | Translation machinery scores add +0.07: global translation capacity explains part of protein level |
| M4-H6 | Better than M3 on the 8 extra splits (0.409) and in MSE, worse on the 3-split mean |
| M5-ALL | Best comparison model |
| M6-MLP | No gain over the Ridge-based M3; a few hundred samples per protein are not enough for a non-linear model |

The high mean MSE of M3, M5 and M6 on the extra splits (1.6–2.0) seems to come from RNA × score interaction values of unseen tissues falling outside the training range. The rank metric ρ is affected much less.

---

## 2-7. Limitations

- M0–M6 are ports of the mechanism-study code to the pilot data. Hyperparameters other than Ridge α keep their original values; tuning them for this data could raise some models.
- T2Pdecoder (paper) was retrained per split with the paper's recipe; the paper's original weights were not used.
- The GAT graph and modules were trained once on RNA from the GATention notebook's Train cell lines. No protein values were used, but test cell lines of the `random` and `leave_tissue_out` splits may have contributed RNA to the graph structure.
- All results are on the pilot panel (923 cell lines, 300 proteins). Generalisation to other protein panels or tumour tissue must be checked separately.

## Files in This Branch

| File | Description |
|---|---|
| `trans2prot_benchmark_pilot.ipynb` | Full notebook with outputs |
| `benchmark_pilot_metrics.tsv` | Aggregate metrics per split and model |
| `benchmark_pilot_per_protein.tsv` | Per-protein Pearson, Spearman, MSE, RMSE and R² per split and model |
| `figures/benchmark_*.png` | Figures shown above |

## External Dependencies

The notebook reads inputs that are not part of this repository:

| Input | Used for |
|---|---|
| trans2prot pilot project (`data/`, `results/predictions.csv.gz`) | RNA / protein matrices and the pilot test sets |
| T2Pdecoder V1.0.0 source (`src/model.py`, gene and protein lists, released pan-cancer encoders) | T2Pdecoder (paper) and M0 |
| T2Pdecoder mechanism-study repository (`config/study_config.json`, TEDD and POSTAR3 priors) | M0–M6 |

Update the paths at the top of the notebook (`pilot_root`, `t2p_root`, `mech_root`) to your local copies before running it.
