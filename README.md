# Benchmark

Notebook: [`trans2prot_benchmark_pilot.ipynb`](trans2prot_benchmark_pilot.ipynb)

GATention is compared with eight models of the **T2Pdecoder family** on the same data, the same splits and the same evaluation function. Every model is retrained on each split's Train cell lines.

| Group | Models | In one line |
|---|---|---|
| Published deep model | T2Pdecoder (paper) | Contrastive RNA/protein encoders + protein VAE decoder |
| Mechanism study | M0–M6 | T2Pdecoder backbone + per-protein residual correction with translation-related features |
| This work | GATention | Learned gene network → module kernels with network-based attention → kernel ridge |

---

## 1. Compared Models in Detail

### 1-1. T2Pdecoder (paper)

T2Pdecoder ([Lucienxy/T2Pdecoder](https://github.com/Lucienxy/T2Pdecoder), V1.0.0) is a multi-omics deep learning model that predicts relative protein abundance from transcriptomes. It was built on CPTAC pan-cancer tumour samples with 18,860 input genes and 5,738 output proteins.

```mermaid
flowchart LR
    R[RNA<br/>18,860 genes] --> ER[RNA encoder<br/>951-184-162 → 12]
    P[Protein] --> EP[Protein encoder<br/>951-184-162 → 12]
    ER -. CLIP cosine loss .- EP
    EP --> Z[Protein embedding<br/>12-dim]
    P --> V[BN-VAE encoder<br/>470-462-244 → 12]
    V -. latent mean ≈ embedding .- Z
    V --> D[VAE decoder<br/>12 → 244-462-470 → proteins]
    ER -- at prediction --> D
```

| Stage | What is trained | Details |
|---|---|---|
| 1. CLIP pre-training | RNA encoder and protein encoder | Each is an MLP (input → 951 → 184 → 162 → 12) with BatchNorm. A cosine embedding loss pulls the RNA and protein embeddings of the **same** sample together and pushes **different** samples apart. 100 epochs, batch 68, Adam lr 5e-4 |
| 2. BN-VAE | Protein VAE (protein → 470 → 462 → 244 → 12-dim latent → mirror decoder), dropout 0.1 | Batch-normalised latent mean (BN-VAE, prevents posterior collapse). Loss = reconstruction + KL divergence (weight 1) + MSE between the latent mean and the CLIP protein embedding. 200 epochs, batch 184, lr 5e-4 |
| 3. Prediction | – | RNA → RNA encoder → row-standardised 12-dim embedding → VAE **decoder** → proteins |

**How it was run here.** The original `src/model.py` is imported unchanged and the whole recipe is retrained on each split's Train cell lines, with a 10% inner holdout for the best epoch. Genes are matched by HGNC symbol: 18,476 of the 18,860 input genes exist in the pilot RNA; missing genes are set to 0 after z-scoring, as the original `process.py` does. The output layer covers the 300 pilot proteins.

### 1-2. T2Pdecoder Mechanism Study (M0–M6)

The mechanism study ("T2Pdecoder mechanism-aware residual study", an internal project) asks **why** T2Pdecoder misses part of the protein signal. It keeps T2Pdecoder as a backbone (M0) and tests hypotheses about translation by adding per-protein correction terms.

| Hypothesis | Idea | Feature |
|---|---|---|
| **H1** translation efficiency | Proteins whose mRNA is translated efficiently follow their RNA differently | TEDD translatome database priors per gene: log2 median translation efficiency (TE), TE IQR, translation ratio (TR), EVI |
| **H3** translation machinery | A cell's overall capacity to make protein shifts every protein | Mean z-score of ribosomal protein genes (RPL/RPS, 98 genes), initiation factors (EIF, 56) and elongation factors (EEF, 14) |
| **H6** RNA-binding proteins | RBPs bound to an mRNA change its translation or stability | POSTAR3 RBP → target binding matrix $B$; $\mathrm{RBPScore}_{cp} = \sum_r z_{cr} B_{rp}$ (180 RBPs with pilot RNA, 28,796 edges to pilot proteins) |

All residual models predict the M0 residual per protein with a ridge regression:

$$
\hat{y}_{cp} = \mathrm{M0}_{cp} + \bar{r}_p + \sum_k \beta_{pk}\,z_{cpk}, \qquad r_{cp} = y_{cp} - \mathrm{M0}_{cp}
$$

| Model | Features $z_{cpk}$ (per cell line $c$, protein $p$) | Count |
|---|---|---|
| **M0 T2Pdecoder** | No correction. Released pan-cancer CLIP encoders (trained by the original authors on 1,351 CPTAC tumours) are **frozen**; only the BN-VAE decoder is fitted on Train. The protein encoder expects 5,738 proteins; only 280 pilot proteins overlap, the rest are set to 0 | – |
| **M1 control** | M0 prediction, cognate RNA | 2 |
| **M2-H1** | M1 + RNA × TE, RNA × TE IQR, RNA × TR, RNA × EVI | 6 |
| **M3-H3** | M1 + ribosome, initiation and elongation scores + RNA × each score | 8 |
| **M4-H6** | M1 + RBPScore | 3 |
| **M5-ALL** | M1 + RNA × (TE, TR, EVI) + H3 scores + RNA × H3 + TE × H3 + RBPScore | 15 |
| **M6-MLP** | M3-H3 features into one small MLP **per protein** (8 → 32 → 1, ReLU, dropout 0.2); AdamW lr 1e-3, wd 1e-4, batch 128, ≤ 150 epochs | 8 |

**Selection inside Train.** Each split's Train set is divided 85% fit / 15% inner validation (seed 20261016), which plays the role of the study's validation set:
- M0: best decoder epoch by inner-validation reconstruction error.
- M1–M5: one ridge α from {1e-4 … 1e3} chosen by the inner-validation median per-protein Spearman, then refitted on all Train lines. Features are standardised on Train.
- M6: early stopping on the inner-validation median Spearman (patience 15).

**Result of the original study on CPTAC (for context).** M5-ALL was best (final test median SCC 0.588 vs 0.448 for M0), and H3 was the only hypothesis that passed its randomised negative controls. H1 was collinear with RNA, and real H6 topology did not beat shuffled topology.

### 1-3. GATention

| Component | Description |
|---|---|
| Network | Gated GATv2 gene network and Leiden modules from the GATention-Model branch (`gat_grn_model.pt`, `gat_grn_edges.tsv`, `gat_grn_modules.tsv`) |
| Kernel blocks | 337 = 336 Leiden modules (all graph genes) + 1 block for pilot genes outside the graph; each block combines RNA and the cell-specific GAT view |
| Module attention | $\theta_{pm} = M\cdot\mathrm{softmax}(\beta^\top f_{pm})$ with 4 GAT-graph features (1-hop, 2-hop edge mass, own module, module size) |
| Extra kernels | Top-750-variance genes + cognate genes; cognate gene + 8 strongest GAT neighbours, weighted by $e^{\gamma c_p}$ |
| Targets | Rank-Gaussian scores, mapped back through the Train distribution |
| Selection | β by tissue-grouped 4-fold CV, $(w_{750}, w_{nb}, \gamma, \alpha)$ by tissue-grouped 5-fold CV, all inside Train |
| Runtime | About 11–13 minutes per split on one GPU |

See the [GATention-Model](../../tree/GATention-Model) branch for the full formulation.

---

## 2. Fair Comparison Setup

### Dataset

| Attribute | Description |
|---|---|
| RNA | 923 cell lines × 36,366 genes, log2(TPM + 1), no missing values |
| Protein | 300 protein z-scores with no missing values and high variance |
| Cognate RNA | All 300 proteins have their own gene in the RNA matrix |
| Tissues | 28 |
| Source | Pilot matrices built from Sanger Cell Model Passports RNA-seq and proteomics |

The pilot panel is the intersection where every model can run: T2Pdecoder needs gene symbols and dense matrices, and M1–M6 need a cognate RNA for every protein.

### Splits

| Split | Train | Test | How |
|---|---|---|---|
| `random` | 738 | 185 | Random 20% holdout, seed 42 |
| `leave_tissue_out` | 662 | 261 | `GroupShuffleSplit` by tissue, seed 42. Held-out tissues: Adrenal Gland, Esophagus, Haematopoietic and Lymphoid, Large Intestine, Small Intestine, Thyroid |
| `notebook_tvt` | 644 | 133 | Proteomics Train / Test lines of the GATention notebook (Validation lines unused) |
| Tissue seeds 1–8 | – | 119–370 | Eight more `GroupShuffleSplit` tissue holdouts (section 4) |

The `random` and `leave_tissue_out` test sets were checked to be identical to the pilot project's own test sets.

### Evaluation

| Metric | Definition |
|---|---|
| **Primary: median per-protein Spearman ρ** | For each protein, Spearman between observed and predicted values across test cell lines; median over proteins (same primary metric as the mechanism study) |
| Per-protein Pearson | Median over proteins |
| Pooled MSE, RMSE, MAE, R² | Over all test (cell line, protein) pairs, in protein z-score units |

Only proteins with ≥ 8 test observations are scored (all 300 here). Every model is fitted on Train only, including standardisation, hyperparameter selection and early stopping.

---

## 3. Results on the Three Splits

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

Values are median per-protein Spearman ρ over 300 proteins. MSE is in protein z-score² units (lower is better). Full metrics are in `benchmark_pilot_metrics.tsv`.

**Learned GATention settings per split**

| Split | β (1-hop, 2-hop, own module, size) | $w_{750}$ | $w_{nb}$ | γ | α |
|---|---|---|---|---|---|
| random | −0.06, **+0.33**, −0.02, −0.24 | 1 | 0.5 | 1 | 3.16 |
| leave_tissue_out | +0.09, **+0.15**, −0.04, −0.22 | 1 | 0.5 | 1 | 3.16 |
| notebook_tvt | −0.12, **+0.43**, −0.12, −0.50 | 1 | 0.5 | 1 | 3.16 |

The shared settings are identical on every split, and β always prefers modules reached by **2-hop** GAT paths and, on this 300-protein panel, smaller modules.

### Per-protein Comparison

<img src="figures/benchmark_paired_vs_best_other.png" width="100%" alt="Per-protein comparison with the strongest other model" />

Median per-protein gain of GATention, and the share of proteins where GATention is better:

| Split | vs T2Pdecoder (paper) | vs M0 | vs M5-ALL (strongest other) |
|---|---|---|---|
| random | +0.131 (100%) | +0.468 (100%) | +0.172 (100%) |
| leave_tissue_out | +0.289 (98%) | +0.335 (99%) | +0.126 (95%) |
| notebook_tvt | +0.118 (97%) | +0.456 (100%) | +0.140 (99%) |

Paired Wilcoxon p-values are all close to 0. Per-protein values are in `benchmark_pilot_per_protein.tsv`.

### Observed vs Predicted

<img src="figures/benchmark_observed_vs_predicted.png" width="100%" alt="Observed vs predicted, random split" />

Test-set density on the `random` split for T2Pdecoder (paper), M5-ALL and GATention, on the same scale.

---

## 4. Eight Extra Held-out-tissue Splits

One `leave_tissue_out` split depends heavily on which tissues happen to be held out. Eight more tissue-grouped splits (seeds 1–8, 20% test) were therefore run for all nine models.

<img src="figures/benchmark_tissue_seeds.png" width="90%" alt="Held-out tissue splits" />

| Seed | Test lines | GATention | M5-ALL | T2Pdecoder (paper) | M0 |
|---|---|---|---|---|---|
| 1 | 302 | **0.583** | 0.440 | 0.432 | 0.227 |
| 2 | 370 | **0.594** | 0.401 | 0.389 | 0.133 |
| 3 | 153 | **0.607** | 0.461 | 0.436 | 0.228 |
| 4 | 119 | **0.578** | 0.424 | 0.437 | 0.219 |
| 5 | 147 | **0.561** | 0.272 | 0.395 | 0.013 |
| 6 | 252 | **0.583** | 0.430 | 0.384 | 0.212 |
| 7 | 297 | **0.598** | 0.470 | 0.293 | 0.222 |
| 8 | 256 | **0.575** | 0.420 | 0.378 | 0.244 |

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
- On seed 5, every other model drops sharply (M0 0.013, M1–M6 0.25–0.30), while GATention stays at 0.561.

---

## 5. Which Modules Drive GATention

<img src="figures/benchmark_module_attribution.png" width="100%" alt="Module attribution" />

Because the prediction is a sum of module contributions, each module's share of the prediction variance across test cell lines can be measured (top-750 and neighbour kernels excluded). `module k` is a Leiden module ID, unrelated to the model names M0–M6.

| Module | Genes | Mean share (notebook_tvt) | Proteins that rely on it most |
|---|---|---|---|
| module 3 | 431 | 4.6% | GOLGA2, RPL9, RPS3A |
| module 20 | 254 | 4.0% | YWHAH, PARP1, STMN1 |
| module 120 | 105 | 3.4% | RPS3, RPL7, RACK1 |
| module 19 | 254 | 2.8% | MRPL4, COX5B, PTBP1 |
| module 58 | 172 | 2.7% | CFL1, STIP1, UBE2N |
| module 13 | 275 | 2.7% | PSMC3, EIF2S1, OPA1 |
| module 15 | 267 | 1.8% | VDAC1, ETF1, EIF4B |
| module 284 | 40 | 1.6% | LRPPRC, SLIRP, RPLP0 |
| module 26 | 239 | 1.5% | MTDH, EIF4G1, MESD |
| module 21 | 248 | 1.5% | SMARCC2, PGAM1, PFN1 |

- Ribosome modules (120, 5) and translation initiation / termination modules (13: EIF2S1; 15: EIF4B, ETF1) contribute strongly. This matches why the hand-made translation machinery score of M3-H3 helped. GATention finds such axes from data and weights them differently for each protein.
- Functional modules such as module 20 (YWHAH, PARP1, STMN1), module 19 (mitochondrial ribosome, respiratory chain) and module 58 (CFL1, STIP1) also contribute. No single module dominates (maximum 4.6%).

---

## 6. Interpretation

### Why GATention wins

- **Module-level similarity instead of one cognate gene.** Each protein compares cell lines through whole co-regulated modules, weighted by θ. Module-level expression patterns are more conserved across tissues than single genes, so accuracy drops less on unseen tissues.
- **Many weak signals, regularised.** Kernel ridge with only a handful of shared hyperparameters and 4 attention parameters uses all 36,366 genes without overfitting a few hundred cell lines.
- **Selection that matches the test.** All settings are chosen by tissue-grouped CV, which rewards models that transfer across tissues.

### Comparison models

| Model | Interpretation |
|---|---|
| T2Pdecoder (paper) | Better than M0–M6 when test tissues are also in training (random 0.521, notebook_tvt 0.505), but drops when whole tissues are held out (0.287; 8 extra splits 0.393). The CLIP embedding seems to encode tissue identity, which does not transfer to unseen tissues |
| M0 | Lowest (ρ ≈ 0.2). The frozen encoders were trained on CPTAC tumours with a 5,738-protein panel, only 280 pilot proteins overlap, and the rest of the input is zeros. They do not transfer to cell lines |
| M1 | Adding the cognate RNA lifts ρ from 0.2 to 0.39: the protein's own RNA is the strongest single signal |
| M2-H1 | Same as M1. TEDD values are constant per protein, so RNA × TEDD is almost collinear with RNA (as in the original study) |
| M3-H3 | Translation machinery scores add +0.07: global translation capacity explains part of protein level |
| M4-H6 | Better than M3 on the 8 extra splits (0.409) and in MSE, worse on the 3-split mean |
| M5-ALL | Best comparison model, as in the original CPTAC study |
| M6-MLP | No gain over ridge-based M3; a few hundred samples per protein are not enough for a non-linear model |

The high mean MSE of M3, M5 and M6 on the extra splits (1.6–2.0) seems to come from RNA × score interaction values of unseen tissues falling outside the training range. The rank metric ρ is affected much less.

---

## 7. Limitations

- **Ported comparison models.** M0–M6 are ports of the mechanism-study code to the pilot data. Hyperparameters other than ridge α keep their original values; tuning them for this data could raise some models.
- **Retrained T2Pdecoder.** T2Pdecoder (paper) was retrained per split with the paper's recipe; the paper's own weights were used only in M0.
- **GAT graph scope.** The GAT graph and modules were trained once on RNA from the GATention notebook's Train cell lines. No protein values were used, but test cell lines of the `random` and `leave_tissue_out` splits may have contributed RNA to the graph structure (unsupervised overlap only).
- **Panel.** All results are on the pilot panel (923 cell lines, 300 highly variable, fully observed proteins). Generalisation to other protein panels or tumour tissue must be checked separately.
- **Data quality.** The cell line MZ1-PC has a broken RNA profile (see the Biological-Finding branch) and is still included in these numbers.

## Files in This Branch

| File | Description |
|---|---|
| `trans2prot_benchmark_pilot.ipynb` | Full notebook with outputs |
| `benchmark_pilot_metrics.tsv` | Aggregate metrics per split and model (MSE, MAE, RMSE, pooled R², median/mean per-protein Spearman and Pearson) |
| `benchmark_pilot_per_protein.tsv` | Per-protein Pearson, Spearman, MSE, RMSE and R² per split and model |
| `figures/benchmark_*.png` | Figures shown above |

## External Dependencies

The notebook reads inputs that are not part of this repository. Set the paths at the top of the notebook to your local copies.

| Variable | Input | Used for |
|---|---|---|
| `pilot_root` | trans2prot pilot project (`data/`, `results/predictions.csv.gz`) | RNA / protein matrices and pilot test sets |
| `t2p_root` | T2Pdecoder V1.0.0 source (`src/model.py`, `data/gene_list.csv`, `data/pro_list.csv`, `saved_model/embedding/*.pth`) | T2Pdecoder (paper) and M0 |
| `mech_root` | Mechanism-study project (`config/study_config.json`, TEDD and POSTAR3 prior files) | M0–M6 |
