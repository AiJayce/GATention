# GATention Model

Notebook: [`trans2prot_eda.ipynb`](trans2prot_eda.ipynb)

This branch covers the whole modelling pipeline on the Sanger Cell Model Passports data: data profiling, the gated GATv2 gene network, Leiden module selection, cell-line module attention, and the final predictor **GATention**.

| Step | Section | Output |
|:---:|---|---|
| 0 | Data profiling (EDA) | Missingness, ID overlap, expression heatmaps, Shannon entropy |
| 1 | Fixed Train / Validation / Test split and RNA preprocessing | 1,096 / 235 / 235 RNA cell lines |
| 2 | Candidate gene graph | 36,359 genes, 499,483 candidate edges |
| 3 | Gated GATv2 network learning and validation | `gat_grn_model.pt` |
| 4–6 | Edge selection, Leiden resolution selection, network view | `gat_grn_edges.tsv`, `gat_grn_modules.tsv`, `gat_grn_resolution*.tsv` |
| 7–10 | Module scores, cell-line attention, attention → MLP | Intermediate model (Validation ρ 0.356) |
| 10-2 | **GATention** | Final model (Validation ρ 0.419) |
| 11–13 | Validation RMSE and Spearman | Pooled ρ 0.891, RMSE 0.798 |

---

## 1-1. Data Profiling

| Dataset | Size | Notes |
|---|---|---|
| RNA-seq (`rnaseq_all_20260323`) | 78.8 M rows; 1,898 models × 41,145 genes | Broad + Sanger; `rsem_tpm` 0.4% missing; rows flagged `duplicate = t` removed |
| Proteomics (`Protein_matrix_averaged_20250211`) | 948 cell lines × 8,453 proteins | 38.6% missing |
| DepMap 23Q4 (`OmicsExpressionProteinCodingGenesTPMLogp1`) | 1,479 models × 19,193 genes | No missing values; used for comparison |
| Model / gene metadata | 1,984 models; 42,475 genes | |

- RNA-seq and proteomics share **923 cell lines**. These lines are used for protein prediction.
- Only **47.2%** of RNA-seq genes are protein coding (GENCODE v49). The rest are lncRNAs, pseudogenes and other biotypes, which are kept on purpose (see 1-2).
- For each dataset, the notebook draws a cell line × gene z-score heatmap, per-line expression distribution, missing genes per line and Shannon entropy. The row and column IDs of the heatmaps are saved in `*_cell_line_heatmap.{rows,columns,entropy}.tsv`.

<img src="figures/gatention/eda_rnaseq_heatmap.png" width="100%" alt="RNA-seq heatmap" />

---

## 1-2. Split and RNA Preprocessing

Cell lines are split once by ID into **Train / Validation / Test = 70 / 15 / 15%**. The graph, GAT, module scores, attention and protein models all share this split. All statistics (graph edges, standardisation) come from Train only.

$$
x_{cg} = \log\left(1+\mathrm{TPM}_{cg}\right), \qquad
z_{cg} = \mathrm{clip}\left(\frac{x_{cg}-\mu_{t(c),g}}{\max(\sigma_g,\,0.1)},\,-10,\,10\right)
$$

| Choice | Reason |
|---|---|
| log1p(TPM) | Raw TPM lets a few extreme cell lines dominate the correlations |
| Tissue centring ($\mu_{t(c),g}$) for the graph | Stops tissue identity from creating gene–gene correlation |
| SD floor 0.1 and ±10 clipping | Near-constant Train genes (SD down to 0.004) gave Validation z-scores up to 861; mean Validation z² fell from 1.51 to 0.79 |
| No expression or biotype filter | Lets the GAT itself decide whether lncRNAs and pseudogenes are useful neighbours |

Only two conditions are applied: the gene is observed in every Train cell line, and it varies in Train. This leaves **36,359 graph genes**.

---

## 2. Candidate Gene Graph

For every gene, the 16 genes with the highest positive Train Pearson correlation are linked, and the graph is made symmetric. The result has **499,483 undirected candidate edges** (median 20 candidates per gene, no isolated genes). The candidate graph limits which edges the GAT can choose; it is not the final network.

---

## 3. Gated GATv2 Network Learning

**Task:** each cell line is one sample. In every Train cell line, 25% of the genes are masked, and the model reconstructs them from their candidate neighbours. Cell-line ID and tissue are not inputs, so the trained model applies directly to new cell lines.

| Component | Description |
|---|---|
| GATv2 attention (4 heads × 8 channels) | Attention depends on both the target and the neighbour gene, so the same neighbour gets different weights in different cell lines |
| Gene embedding (16-dim) | Learned vector per gene |
| Sink | A "use no neighbour" option per node, so switching edges off cannot leak information through softmax renormalisation |
| Edge gate $g_e \in [0,1]$ | Learned per candidate edge; L1 penalty (0.02) on the mean gate switches unhelpful edges off |
| Checkpoint | Lowest masked MSE on Validation cell lines (2,500 steps) |

**Edge score** $= g_e \times r_e$ (learned gate × Train correlation). The edge score measures contribution to reconstruction. It does not imply direction or causality.

### 3-1. Network Validation

<img src="figures/gatention/gat_network_validation.png" width="100%" alt="GAT network validation" />

The GAT network is compared with two networks that keep 4 neighbours per gene from the same candidate graph.

| Network | Edges | Masked MSE (GAT predictor) | Masked MSE (neighbour average) | Validation RNA r (median) | Protein r (median) |
|---|---|---|---|---|---|
| **GAT** (gate × correlation) | 119,415 | **0.508** | **0.527** | 0.383 | 0.123 |
| Correlation top-4 | 125,435 | 0.519 | 0.544 | 0.416 | 0.126 |
| Random top-4 of candidates | 135,472 | 0.579 | 0.586 | 0.330 | 0.111 |
| Random gene pairs | – | – | – | 0.031 | 0.025 |

All 6 checks pass: the GAT beats the gene mean and correlation-weighted neighbours, its edges reconstruct better than correlation top-4 with both predictors, and they replicate in Validation RNA and at the protein level well above random gene pairs. Edge gates agree with attention (Spearman 0.82), and only 13.9% of edges stay within ±20% of uniform attention. The previous GATv1 network had 99% of its attention there.

### 3-2. Collapse Check

| Check | Result | Criterion |
|---|---|---|
| Uses neighbour messages | MSE 0.453 vs embedding-only 0.787 | < 80% of embedding-only |
| Depends on the input cell line | Shuffled neighbours: MSE 1.165 | > 20% increase |
| Attention not collapsed to the sink | Sink fraction median 0.192 | < 0.9 |
| Predictions vary across cell lines | Variance ratio median 0.508 | > 0.1 |
| Predictions track actual values | Per-gene r median 0.634 | > 0.2 |

About 9% of genes (3,286) have r < 0.1. Of these, 53% are pseudogenes and 99% are barely expressed in Train (median fraction of lines with TPM ≥ 1: 0%). These genes have almost no variation to predict.

### 3-3. Gene Filter Comparison

The same GAT is trained on all genes and on a filtered set (TPM ≥ 1 in ≥ 10% of Train lines). Errors are compared on the shared core genes only.

| Core genes | All-gene graph | Filtered graph |
|---|---|---|
| All core (all candidate edges) | **0.4825** | 0.4957 |
| All core (selected 4 neighbours) | **0.5514** | 0.5630 |
| lncRNA | **0.5228** | 0.5485 |

Adding non-coding genes lowers the core-gene error by 1–3%, and non-coding neighbours receive attention in proportion to their share of the candidates.

---

## 4–5. Edge Selection and Leiden Resolution

Each gene keeps its 4 highest-scoring neighbours; the union gives an undirected network of **119,415 edges** (edge Jaccard with correlation top-4: 0.365).

Each Leiden resolution γ is scored by:

- **Stability:** mean ARI against 8 graphs with 10% of edges removed and 7 reseeded runs
- **Coherence gain:** within-module Validation RNA correlation minus that of size-matched random modules
- **Largest module fraction**

**Selection rule:** (1) largest module ≤ 10% of genes → (2) stability ≥ 90% of the best → (3) highest coherence gain.

<img src="figures/gatention/leiden_resolution.png" width="80%" alt="Leiden resolution selection" />

| γ | Modules | Largest | Stability | Coherence gain | Status |
|---|---|---|---|---|---|
| 0.75 | 51 | 20.4% | 0.745 | 0.084 | giant module (previous rule) |
| 1 | 55 | 16.9% | 0.701 | 0.087 | giant module |
| 4 | 166 | 3.5% | 0.659 | 0.116 | eligible |
| **10** | **336** | **1.9%** | **0.630** | **0.134** | **selected** |
| 12 | 383 | 1.6% | 0.585 | 0.137 | unstable |
| 20 | 577 | 0.7% | 0.566 | 0.147 | unstable |

### 5-1. Validation of the Selection Rule

The rule is checked with signals it did not use: a ridge model predicting protein from module scores, cell-line bootstrap, size-matched random modules and protein co-variation. All 5 checks pass.

| Rule | γ | Largest module | Ridge protein ρ |
|---|---|---|---|
| **This rule** | **10** | 1.9% | **0.335** |
| Previous rule (stability × modularity) | 0.75 | 20.4% | 0.281 |
| Highest modularity | 1 | 16.9% | 0.295 |
| Highest stability | 0.25 | 55.6% | 0.270 |
| Best over all checked γ | 16 | 0.9% | 0.343 |

- Giant-module resolutions predict protein significantly worse (95% CI entirely below the selected γ).
- Leiden modules beat size-matched random modules at the selected γ. Above γ ≈ 24 this gain disappears: extra performance there comes from more features, not from network structure.
- The RNA coherence gain used for selection tracks protein co-variation across γ (Spearman 0.99).

## 6. Network View

<img src="figures/gatention/gat_network.png" width="80%" alt="GAT network coloured by Leiden module" />

36,359 genes, 119,415 GAT-weighted edges, 336 Leiden modules (72,203 within-module and 47,212 between-module edges). Positions are for visualisation only.

---

## 7–10. Intermediate Model: Module Attention → MLP

- **Module score (7):** mean of the module genes' log1p z-scores (Train mean/SD with the 0.1 floor). 1,566 cell lines × 336 modules.
- **Cell-line attention (8–9):** a 4-head attention reconstructs masked module scores. Best Validation masked MSE 0.419 (Train-mean baseline 0.884).
- **Protein MLP (10):** input = concatenated head outputs + module scores; 1 × 512 hidden layer, input dropout 0.6, weight decay 1, chosen by Train 4-fold CV; 5-seed ensemble. Validation is used once for evaluation.

| Input | Validation mean ρ |
|---|---|
| Previous setup (mean attention weights, 2 × 128) | 0.311 |
| Attention head outputs only | 0.309 |
| Module scores only | 0.354 |
| **Attention heads + module scores** | **0.356** |
| Eigengene PC1–3 instead of the mean (10-1) | 0.361 |

The attention outputs add nothing beyond the module scores. This motivated the move from the MLP to GATention.

---

## 10-2. GATention: Final Model

For protein $p$, the prediction is a kernel ridge regression with the kernel

$$
K_p = \sum_{m} \theta_{pm}\left(K^{\mathrm{RNA}}_m + K^{\mathrm{GAT}}_m\right) + w_{750}\,K_{\mathrm{top750}} + w_{nb}\,e^{\gamma c_p}\,K_{\mathrm{nb}(p)}
$$

$$
\theta_{pm} = M \cdot \mathrm{softmax}_m\left(\beta^\top f_{pm}\right)
$$

| Term | Description |
|---|---|
| $K^{\mathrm{RNA}}_m$ | Linear kernel on all genes of Leiden module $m$ (log1p z-score × $\sqrt{\mathrm{SD}}$) |
| $K^{\mathrm{GAT}}_m$ | **Cell-specific GAT view:** each gene is masked once (4 gene groups) and re-predicted by the trained GAT using that cell line's own edge attention |
| $\theta_{pm}$ | Module attention; $f_{pm}$ = 1-hop edge mass, 2-hop edge mass, own-module flag and module size between the protein's gene and module $m$. Only the 4 values of β are learned |
| $K_{\mathrm{top750}}$ | Top-750 Train-variance genes plus cognate genes |
| $K_{\mathrm{nb}(p)}$ | The protein's own gene and its 8 strongest GAT neighbours; weighted by $e^{\gamma c_p}$, where $c_p$ is the standardised Train Spearman between the protein and its own RNA |
| Target | Rank-Gaussian scores of each protein's Train values, mapped back through its Train distribution |

**Training (644 Train cell lines only):**
1. β is learned by minimising tissue-grouped 4-fold CV error inside Train (400 well-observed proteins).
2. $w_{750}$, $w_{nb}$, $\gamma \in \{0,1\}$ and ridge α are shared by all proteins, chosen by tissue-grouped 5-fold CV (300 proteins).
3. Each protein is fitted on its observed Train cell lines.

Tissue-grouped CV is used because leave-one-out lets cell lines of the same tissue predict each other: it picks almost no regularisation and generalises worse.

**Learned settings:** β = (1-hop −0.04, 2-hop +0.30, own module −0.05, module size +0.18); $w_{750}$ = 1, $w_{nb}$ = 0.5, γ = 1, α = 3.16.

<img src="figures/overview/gatention_validation.png" width="100%" alt="GATention validation" />

| Model | Validation mean ρ | Median ρ |
|---|---|---|
| Ridge on module scores (5-1) | 0.335 | – |
| Attention → MLP (10) | 0.356 | 0.374 |
| **GATention (10-2)** | **0.419** | **0.439** |

GATention is better than attention → MLP for 76% of proteins. The modules that drive predictions are mostly lineage programs: epithelial (M3: GRHL2, KDF1), neuronal (M4: SYP, CPLX2), stromal (M6: ELN), cell cycle (M20: BIRC5, KIF2C), interferon / antigen processing (M25: PSMB8, IFIT1), intestinal (M18: HNF4A), myeloid (M8: TYROBP) and cancer–testis antigens (M11: MAGEC2).

---

## 11–13. Validation Metrics

<p>
<img src="figures/gatention/validation_obs_vs_pred.png" width="38%" alt="Observed vs predicted" />
<img src="figures/gatention/validation_gene_rmse.png" width="60%" alt="Per cell line gene RMSE" />
</p>

| Cell lines | Pairs | RMSE | Spearman ρ | Median per-line gene RMSE |
|---|---|---|---|---|
| 146 | 752,041 | 0.798 | 0.891 | 0.543 |

The Validation set was not used to choose any setting. Test cell lines have not been used yet.

---

## Progress Log

| Stage | Validation mean ρ |
|---|---|
| Original notebook (GATv1, 54 modules, MLP 2 × 128) | 0.296 |
| Gated GATv2 + new Leiden rule | 0.309–0.312 |
| Tuning (log1p scores, head outputs + scores, 1 × 512 MLP, ensemble) | 0.357 |
| **GATention** | **0.419** |

## Files in This Branch

| File | Description |
|---|---|
| `trans2prot_eda.ipynb` | Full notebook with outputs |
| `gat_grn_model.pt` | Trained gated GATv2 and its preprocessing statistics (used by the other branches) |
| `gat_grn_edges.tsv` | Selected edges: `gene_id_a`, `gene_id_b`, `edge_score`, `candidate_pearson_r` |
| `gat_grn_modules.tsv` | `gene_id`, `label`, `module`, `module_size` |
| `gat_grn_resolution.tsv` | Resolution sweep: stability, coherence, largest module, status |
| `gat_grn_resolution_validation.tsv` | 5-1 validation of the resolution rule |
| `original_gat_grn_modules_20261126.tsv` | Modules of the earlier GATv1 pipeline, kept for comparison |
| `notebook_tvt_protein_split.tsv` | Proteomics Train / Validation / Test cell lines |
| `*_cell_line_heatmap.{rows,columns,entropy}.tsv` | Heatmap row/column IDs and per-line Shannon entropy |

## Notes

- Raw data are read from `../data/raw` (or `data/raw`) and `../data/reference/gencode_v49_gene_biotypes.tsv`.
- GPU training makes the GAT graph differ slightly between runs; the module count moves by a few (336 in the saved run) and ρ by about ±0.003.
- Edge scores describe contribution to expression reconstruction, not regulatory direction or causality.
