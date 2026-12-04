# Biological Finding

Notebook: [`reason_finding.ipynb`](reason_finding.ipynb)

**Question:** which gene network modules help protein prediction, which ones hurt it, and why are some proteins hard to predict?

GATention predicts each protein as an **exact sum of module contributions**. This notebook uses that property in two directions:

- **Forward:** protein → module attention θ → module kernel → prediction. Which modules help or hurt, and do failures cluster in a module?
- **Reverse:** one cell line's error → module → gene → GAT neighbour. What produced a specific wrong prediction?

> "Helps" and "hurts" refer to **prediction**, not to biological regulation of translation. The interpretations of shared residuals and stoichiometry are hypotheses consistent with the literature.

## Main Findings

| # | Finding | Evidence |
|:---:|---|---|
| 1 | The hardest proteins are **ribosomal proteins**, spliceosomal snRNPs and RNA-binding proteins | Lowest-ρ quartile: RPS9, RPL15, RPS24, SNRPA, SNRPC, SAFB2, PTBP1 … |
| 2 | Failures concentrate in **one module: the ribosome module 120** | 16 of 29 member proteins fail (55% vs 25%), Fisher q = 0.010 |
| 3 | Their residuals **move together**: a protein-level shared factor that RNA does not carry | Within-tissue residual correlation 0.59 vs 0.11 for other pairs |
| 4 | The model did **not** miss linear module signals | 6 of 101,100 residual–module pairs significant; adding module scores makes predictions worse |
| 5 | **Lineage marker modules mislead other lineages** | e.g. neuronal module 4 pulls down RPS24 in a small-cell lung cancer line |
| 6 | Ribosomal proteins follow the **ribosome module RNA, not their own mRNA** | Within-tissue lasso: module 120 selected (+) for 47 of 75 failure proteins; own-RNA coefficient mostly 0 |
| 7 | A **broken RNA sample** (MZ1-PC) was found | Errors 4× larger than other lines; 36,307 of 36,366 genes below TPM 1 |

---

## 1. Setup

| Item | Description |
|---|---|
| Data | Pilot panel: 923 cell lines × 36,366 genes (log2 TPM + 1), 300 protein z-scores (no missing values), 28 tissues |
| Analysis cell lines | **790** = Train + Validation of the GATention notebook's proteomics split. The 133 Test lines are never used |
| Folds | Tissue-grouped `GroupKFold(5)`: every tissue is in exactly one fold, so each fold is an **unseen-tissue** test (157–161 lines, 3–7 tissues per fold) |
| Model | GATention, same code and network files as the Benchmark branch. β and the shared settings are re-selected inside each fold's training lines |
| Output (`reason_finding_oof.npz`) | Out-of-fold prediction for all 790 lines, its rank-Gauss score, and every module's additive contribution $\theta_{pm}\,K_m(\cdot,\mathrm{Train})\,c_p$ (about 1 h to compute) |

Out-of-fold median per-protein ρ = **0.591**. Leiden-module blocks carry a median **14%** of the prediction variance; the rest comes from the top-750 and cognate / GAT-neighbour kernels.

---

## 2. Failure Proteins

<img src="figures/reason_protein_performance.png" width="100%" alt="Per-protein performance" />

Per-protein Spearman ρ and RMSE (z-score scale) are computed over the 790 out-of-fold predictions. The **failure group** is the lowest-ρ quartile.

| Statistic | Value |
|---|---|
| Median ρ (IQR) | 0.591 (0.505–0.673) |
| Median RMSE | 0.837 |
| Failure group | **75 proteins**, ρ ≤ 0.505 |
| Also in the highest-RMSE quartile (RMSE ≥ 0.895) | 63 of 75 |
| Spearman(ρ, RMSE) | −0.95 |

**Worst 15 proteins**

| Protein | Own module | ρ | RMSE | Own RNA–protein ρ | Tissue η² |
|---|---|---|---|---|---|
| RPS9 | M120 (ribosome) | 0.281 | 0.990 | 0.085 | 0.081 |
| RPL15 | M120 (ribosome) | 0.294 | 0.964 | 0.140 | 0.064 |
| RPS24 | M54 | 0.301 | 0.957 | 0.009 | 0.111 |
| SNRPA | M29 (RNA metabolism) | 0.321 | 1.022 | 0.282 | 0.061 |
| SNRPC | M43 | 0.331 | 0.979 | 0.102 | 0.110 |
| SAFB2 | M19 | 0.331 | 0.950 | 0.241 | 0.108 |
| PTBP1 | M265 (splicing) | 0.335 | 0.962 | 0.267 | 0.213 |
| RPS10 | M120 (ribosome) | 0.336 | 0.969 | 0.213 | 0.129 |
| COPZ1 | M96 | 0.342 | 0.935 | 0.242 | 0.139 |
| TPR | M50 | 0.350 | 0.919 | 0.141 | 0.107 |
| RPL3 | M120 (ribosome) | 0.351 | 0.951 | 0.172 | 0.094 |
| RPL27 | M120 (ribosome) | 0.355 | 0.922 | 0.084 | 0.109 |
| PAFAH1B1 | M47 | 0.360 | 0.970 | 0.298 | 0.072 |
| SMU1 | M155 | 0.361 | 0.974 | 0.279 | 0.189 |
| RPL18 | M120 (ribosome) | 0.377 | 0.928 | 0.191 | 0.077 |

All 75 are in `reason_finding_protein_table.tsv`.

### Confounders Unrelated to Modules

<img src="figures/reason_confounders.png" width="100%" alt="Confounders" />

Some proteins are hard to predict whatever the modules do. These properties are checked first:

| Property | Spearman with ρ | Failure median | Success median | Mann–Whitney p |
|---|---|---|---|---|
| Own RNA–protein ρ | **0.72** | 0.22 | 0.40 | < 1e-4 |
| Protein tissue η² (share of variance explained by tissue) | **0.55** | 0.14 | 0.24 | < 1e-4 |
| Own RNA mean | −0.05 | 7.16 | 7.02 | 0.29 |
| Own RNA SD | 0.14 | 0.67 | 0.68 | 0.21 |
| Protein \|skewness\| | −0.04 | 0.54 | 0.60 | 1.00 |
| Own gene's GAT edge mass | −0.03 | 1.75 | 1.66 | 0.31 |
| Own module size | 0.07 | 5.03 | 5.18 | 0.24 |

These properties explain 71% of the variance of ρ in-sample and **67% in 5 × 5-fold CV**. Failure proteins track their own RNA only half as well as success proteins and vary less between tissues. Abundance, skewness and network connectivity do not matter. The residual, `rho_adjusted` = ρ minus this linear fit, is the target in section 6.

---

## 3. Module Knock-out: Helps vs Hurts

<img src="figures/reason_module_knockout.png" width="100%" alt="Module knock-out" />

**Method.** For protein $p$, module $m$'s additive part is removed from the out-of-fold prediction (in rank-Gauss space) and ρ is recomputed without refitting:

$$
\Delta\rho_{pm} = \rho\left(y_p,\ \hat{z}_p\right) - \rho\left(y_p,\ \hat{z}_p - \mathrm{part}_{pm}\right)
$$

$\Delta\rho > 0$: the module **helps** protein $p$. $\Delta\rho < 0$: the protein is predicted better without it. For each module, a Wilcoxon test asks whether the 300 values of $\Delta\rho$ differ from 0, and a Mann–Whitney test asks whether they differ between failure and success proteins (BH correction).

**Size of the effect.** Removing one module changes ρ by 0.0002 on average (maximum 0.022). Module effects are statistically clear but small, because module kernels carry only 14% of the prediction variance.

| Result | Modules (BH q) |
|---|---|
| Helps on average | **73** (q < 0.05) |
| Hurts on average | **109** (q < 0.05) |
| Different effect on failure vs success proteins | 91 (q < 0.1) |

**Modules that help most**

| Module | Genes | Hub genes | Mean θ | Interpretation |
|---|---|---|---|---|
| module 120 | 105 | RPL3, RPS18, PFDN5, RPL6, RPL7A | **2.00** (largest) | Ribosome; effect larger in failure proteins (Δρ 0.0010 vs 0.0002) |
| module 78 | 151 | G3BP2, THAP6, CENPC, SEC24B | 1.03 | mRNA processing |
| module 59 | 171 | CYR61, TGFBI, CCDC80, THBS1 | 0.78 | Extracellular matrix |
| module 21 | 248 | NKTR, NR2C2, PDCD6IP | 1.02 | mRNA processing |
| module 20 | 254 | BIRC5, CDC45, TUBA1B, PLK1 | 1.38 | Cell cycle |

**Modules that hurt most**

| Module | Genes | Hub genes | Interpretation |
|---|---|---|---|
| module 4 | 410 | SVOP, CHRNB2, SCRT1, SCG3 | Neuronal |
| module 16 | 264 | IFNA2, OR5H7P, OR2T29 | Olfactory receptors |
| module 27 | 236 | MS4A1, CLEC17A, SPI1, TLR10 | B cell / immune |
| module 5 | 373 | RPL8P4, RPL5P23, EEF1A1P9 | Ribosomal pseudogenes |
| module 110 | 119 | GPX2, TOX3, AGR2 | Intestinal mucus |
| module 172 | 82 | HLA-E, TAPBP, PSMB8, PSMB9 | MHC-I antigen processing |

Helpful modules describe **global cell state** (proliferation, translation capacity). Harmful ones are **lineage markers**: on an unseen tissue their similarity pulls in the wrong cell lines as neighbours. Modules that act differently on failures include module 35, module 2, module 58 and module 235 (ER stress / UPR).

---

## 4. Failures Concentrate in the Ribosome Module

<img src="figures/reason_own_module.png" width="100%" alt="Own module and shared residuals" />

**Method.** (a) For every Leiden module that contains the genes of ≥ 3 panel proteins (43 modules), a one-sided Fisher test asks whether failures are over-represented. (b, c) For protein pairs in the same module, within-tissue correlations are compared at three levels: observed protein, own RNA, and GATention residual.

| Own module | Proteins | Failures | Failure share | Fisher q |
|---|---|---|---|---|
| **module 120** | 29 | 16 | **55%** | **0.010** |
| module 265 | 12 | 5 | 42% | 1.0 |
| module 19 | 9 | 4 | 44% | 1.0 |
| module 29 | 7 | 3 | 43% | 1.0 |
| Overall | 300 | 75 | 25% | – |

| Mean within-tissue correlation | Same module | Different modules |
|---|---|---|
| Observed protein | 0.312 | 0.077 |
| Own RNA | 0.381 | 0.103 |
| GATention residual | 0.301 | 0.106 |

| Module | Proteins | Failure share | Protein r | RNA r | **Residual r** |
|---|---|---|---|---|---|
| **module 120** | 29 | 0.55 | **0.607** | 0.436 | **0.592** |
| module 49 | 3 | 0.33 | 0.490 | 0.190 | 0.560 |
| module 235 | 6 | 0.00 | 0.501 | 0.460 | 0.537 |
| module 265 | 12 | 0.42 | 0.295 | 0.475 | 0.249 |

In module 120, proteins correlate with each other **more** than their RNAs do (0.61 vs 0.44), and what the model misses is shared across the whole module (residual r 0.59).

**Interpretation.** Ribosomal proteins are assembled into a complex in fixed stoichiometry, and unassembled subunits are degraded. Their amounts therefore follow a shared "total ribosome" factor rather than each protein's own mRNA. That factor lives at the protein level and is not visible in RNA, which explains why these proteins fail.

---

## 5. Did the Model Miss Module Signals?

### 5-1. Residual–module association (within tissue)

<img src="figures/reason_residual_modules.png" width="100%" alt="Residual vs module scores" />

**Method.** Module score = $\sqrt{\sigma_g}$-weighted mean of the module's gene z-scores. Each protein's residual (observed − predicted) and each module score are rank-transformed, **tissue means are subtracted from both**, and the correlation is computed for all 300 × 337 pairs (BH correction; 761 degrees of freedom). Tissue centring prevents tissue identity from creating associations.

| Result | Value |
|---|---|
| Significant pairs (q < 0.05) | **6 of 101,100** |
| Proteins with ≥ 1 significant module | failure 1%, success 2% |
| Modules linked more to failure residuals (Fisher q < 0.1) | 0 |

### 5-2. Rescue by re-prediction

<img src="figures/reason_module_rescue.png" width="100%" alt="Module rescue" />

**Method.** In the same tissue folds, a ridge regression **residual ~ 337 module scores** is learned on the other folds and its prediction is added to GATention on the unseen tissue (α per protein from an inner tissue-grouped CV). Two versions: pooled (raw scores) and within-tissue (scores and residuals centred by tissue; test lines centred by their own tissue's RNA mean, without protein values). A protein counts as rescued when Δρ > 0.02.

| Version | Median ρ | Rescued proteins |
|---|---|---|
| GATention | 0.591 | – |
| + pooled rescue | 0.569 | 0 |
| + within-tissue rescue | 0.589 | 0 (failure group 0.441 → 0.439) |

**Conclusion.** GATention has already used the linear information in module RNA. Tissue-level offsets learned on other tissues do not transfer, and within-tissue module signals add nothing.

---

## 6. Explaining Protein Performance from Module Links

<img src="figures/reason_explain_rho.png" width="100%" alt="Explaining rho" />

**Method.** Can a protein's `rho_adjusted` be explained by how it is linked to modules, without using the predictions? Three feature families (one value per module) are compared with elastic net and MLP, scored by protein-level 5-fold × 3-repeat CV R².

| Features | Definition | Elastic net CV R² | MLP CV R² |
|---|---|---|---|
| Network | 1-hop and 2-hop GAT edge mass from the protein's gene to each module (674) | −0.03 | −1.06 |
| Attention θ | Learned module attention, mean over folds (337) | 0.00 | −0.65 |
| **Co-variation r** | Spearman between the protein and each module score (337) | **+0.15** | −0.05 |
| All | 1,348 | +0.07 | −0.61 |

- After removing the confounders, **how a protein co-varies with module expression** explains about 15% of its performance.
- Network position and attention do not explain performance. In the full model only a weak negative effect remains for proteins 1-hop linked to module 120 and module 19.
- With 300 proteins the MLP overfits every feature set, and its module importance disagrees with the elastic net (Spearman −0.04). Interpretation therefore uses the linear model.

---

## 7. Module Verdicts and Functional Annotation

<img src="figures/reason_module_map.png" width="70%" alt="Module map" />

| Verdict | Rule | Modules |
|---|---|---|
| Helps prediction | mean Δρ > 0, Wilcoxon q < 0.05 | 73 |
| Hurts prediction | mean Δρ < 0, q < 0.05 | 109 |
| Failure-specific effect | Δρ differs between failure and success, q < 0.1 | 91 |
| Missed signal in failures | Failure residual link enriched (q < 0.1) or chosen by ≥ 3 failure rescue models | 0 |
| Failures concentrated (own module) | Fisher q < 0.1 | 1 (module 120) |
| Neutral | none of the above | 121 |

The 31 modules that stand out were sent to **Enrichr** (GO Biological Process 2023, Reactome 2022); 21 have a term with adjusted p < 0.05. Results are cached in `reason_finding_enrichr.tsv`.

| Module | Top term | Adjusted p | Overlap |
|---|---|---|---|
| module 120 | Eukaryotic Translation Elongation (Reactome) | 2.5e-129 | 63 |
| module 20 | Cell Cycle (Reactome) | 2.0e-102 | 116 |
| module 95 | Formation of Cornified Envelope (Reactome) | 3.9e-63 | 38 |
| module 315 | MHC Class II Protein Complex Assembly (GO) | 5.5e-27 | 10 |
| module 6 | Extracellular Matrix Organization (Reactome) | 2.4e-22 | 40 |
| module 4 | Neuronal System (Reactome) | 2.5e-22 | 48 |
| module 265 | mRNA Splicing via Spliceosome (GO) | 1.4e-17 | 16 |
| module 172 | Antigen Processing and Presentation of Endogenous Peptide (GO) | 8.2e-17 | 10 |
| module 235 | Unfolded Protein Response (Reactome) | 2.1e-11 | 10 |
| module 17 | Keratinization (Reactome) | 6.3e-11 | 21 |
| module 16 | Detection of Chemical Stimulus in Smell Perception (GO) | 3.3e-09 | 16 |
| module 27 | Immune System (Reactome) | 6.6e-08 | 52 |
| module 3 | Tight Junction Assembly (GO) | 1.3e-05 | 11 |
| module 73 | Signaling by BRAF and RAF1 Fusions (Reactome) | 1.6e-04 | 7 |
| module 29 | Metabolism of RNA (Reactome) | 4.8e-04 | 24 |

### Per-protein summary

<img src="figures/reason_failure_examples.png" width="100%" alt="Failure examples" />

For each failure protein, `reason_finding_protein_table.tsv` lists the most helpful module, the most harmful module, the module most linked to its residual and the rescue result. The figure shows the three worst failure proteins that share their own module with other panel proteins: predicted vs observed (top), and the protein's residual against the mean residual of the other proteins in its module (bottom).

---

## 8. Reverse Attention: Tracing Errors per Cell Line

The forward model goes **protein → θ → module kernel → prediction**. Here the direction is reversed, starting from one cell line's error.

| Level | Decomposition | Exact? |
|---|---|---|
| Module | $\hat{z}_{np} = \sum_m \mathrm{part}_{npm} + \text{non-module kernels}$. Harm $= \lvert e_{np}\rvert - \lvert e_{np} + \mathrm{part}_{npm}\rvert$: how much the error would shrink without module $m$ (> 0: $m$ pushed the prediction away from the truth) | Exact additive split |
| Gene | $\mathrm{part}_{npm} = \frac{\theta_{pm}}{s}\sum_{g\in m}\left(F_{ng}\,W^F_{pg} + H_{ng}\,W^H_{pg}\right)$, with $W^F_p = F_{\mathrm{Train}}^\top c_p$ and $W^H_p = H_{\mathrm{Train}}^\top c_p$. $F$ = RNA features, $H$ = GAT-view features | Exact (max difference 1e-5) |
| GAT neighbour | Attention the trained GAT gives each neighbour when it re-predicts the gene in that cell line | The GAT's actual attention |

Errors are measured in the model's own space: the observed value is mapped into rank-Gauss scores with that fold's Train distribution, and $e = z_{\mathrm{obs}} - z_{\mathrm{pred}}$ (positive = under-predicted). The gene level needs each fold's ridge coefficients $c_p$, so the folds are refitted with the same code and seeds (`reason_finding_reverse.npz`, about 1 h). The refit reproduces the cached predictions (module parts differ by at most 4e-6).

### 8-1. Module level

<img src="figures/reason_reverse_modules.png" width="100%" alt="Reverse attention: modules" />

| Result | Value |
|---|---|
| Median \|error\|, failure vs success proteins | 0.60 vs 0.50 |
| Error shrinkage when the single most misleading module is removed | median **12%** (90th percentile 73%) |

Most errors are **not one bad module**: they come from information the model does not have, in line with the shared residual of section 4.

| Most misleading component (over all line × failure-protein pairs) | Share |
|---|---|
| Non-module kernels (top-750, cognate / neighbours) | 37.8% |
| module 3 (tight junction, epithelial) | 7.1% |
| module 120 (ribosome) | 3.5% |
| module 13 | 2.8% |
| module 4 (neuronal) | 2.2% |
| module 27 (immune) | 2.1% |
| module 19 (complex I) | 2.0% |
| module 20 (cell cycle) | 1.8% |

The non-module kernels are also the most helpful component on average: being the largest part, they are wrong by the most when they are wrong.

### 8-2. Cell-line context

<img src="figures/reason_reverse_line_context.png" width="100%" alt="Cell-line context" />

Each line's mean failure-protein error is linked to Sanger model annotations.

| Annotation | Categories | η² | Kruskal p | p after removing tissue means |
|---|---|---|---|---|
| Tissue | 28 | 0.089 | < 1e-4 | – |
| Cancer type | 42 | 0.104 | < 1e-4 | 0.55 |
| Sample site | 13 | 0.018 | 0.010 | 0.55 |
| Growth (adherent / suspension) | 4 | 0.003 | 0.063 | 0.24 |
| Tissue status (primary / metastasis) | 4 | 0.003 | 0.20 | 0.55 |

Tissue and cancer type explain part of the error. Once tissue is accounted for, primary vs metastasis, growth mode and sample site add nothing.

**Lineage marker modules mislead other lineages**

| Misled tissues | Most misleading module (mean harm) |
|---|---|
| Haematopoietic and lymphoid | Neuronal module 4 (+0.30); also olfactory module 16 and immune module 27 |
| Lung | Neuronal module 4 (+0.24) (lung includes neuroendocrine small-cell lung cancer) |
| Large intestine, stomach, breast, oesophagus | Epithelial module 3 (+0.57, +0.55, +0.15, +0.13) |
| Liver, pancreas, peripheral nervous system, bladder | Ribosome module 120 (+0.18, +0.11, +0.14, +0.08) |

The same module helps in its own lineage and misleads in others.

### 8-3. Case studies: module → gene → GAT neighbour

<img src="figures/reason_reverse_case_RPS24.png" width="100%" alt="RPS24 case" />

Each panel shows, for one protein and one cell line: the top-10 module contributions (red = pushed away from the truth), gene contributions inside the most misleading module (green = RNA, purple = GAT view), and the attention the GAT gave to neighbours when re-predicting the top GAT-view gene.

| Protein | Cell line | Tissue | Error | z obs → z pred | Misleading module | Top genes | GAT-view gene → attended neighbours |
|---|---|---|---|---|---|---|---|
| RPS9 | MZ1-PC | Pancreas | under | 0.72 → −3.34 | M120 (ribosome) | RPS2, RPLP1, TKT, RPS19 | TKT → CRTAP, GSR, IMPDH2 |
| RPS24 | NCI-H847 | Lung | under | 2.60 → −0.65 | M4 (neuronal) | BEX1, GNG4, KIF1A, SYP, CHGB | BEX1 → BEX4, PTPRN, SNAP91 |
| SNRPA | NCI-H847 | Lung | over | −2.49 → 1.12 | M55 | OTUD3, TRIM62, IPO13 | ZCCHC11 |

**RPS24 in the small-cell lung cancer line NCI-H847:** the neuronal module 4 misled the prediction most. Within it, neuroendocrine markers (BEX1, SYP, CHGB, GNG4) pulled the prediction down, and the GAT view of BEX1 was built mainly from BEX4, PTPRN and SNAP91. Neuroendocrine "similarity" was the wrong information for a ribosomal protein. More cases: [`RPS9`](figures/reason_reverse_case_RPS9.png), [`SNRPA`](figures/reason_reverse_case_SNRPA.png).

### 8-4. Data quality issue: MZ1-PC

| | MZ1-PC | Typical cell line |
|---|---|---|
| Mean error (failure / success proteins) | 3.17 / 3.23 | ~0.7 |
| Genes with TPM < 1 | 36,307 of 36,366 | 22,837 |
| RNA correlation with other lines | 0.06 | 0.88 |
| Ribosome module RNA z | −12 | ~0 |
| Mean protein z | 0.10 (normal) | ~0 |

The pancreatic line MZ1-PC has a failed RNA measurement or processing step, while its proteins look normal. It should be excluded from training and evaluation. As 1 of 790 lines it barely changes the conclusions here, but it is still included in the benchmark numbers.

---

## 9. Modules with Linear Effects on Protein Level

<img src="figures/reason_linear_effects.png" width="100%" alt="Linear effects" />

**Method.** For each protein, a sparse linear model (lasso) explains protein level from **own RNA + 337 module scores**. Every variable is rank-Gauss transformed first, so one extreme sample (such as MZ1-PC) cannot dominate a coefficient. A coefficient is the change in protein SD per 1 SD of the module score, other modules fixed.

| Version | What it shows |
|---|---|
| Pooled | All lines; tissue differences included |
| Within-tissue | Protein and scores centred by tissue: does the protein rise when the module rises **inside the same tissue**? |

Explanatory power is measured by tissue-grouped 5-fold out-of-fold Spearman (lasso α by inner tissue-grouped 4-fold CV).

| Median ρ | Failure | Success |
|---|---|---|
| GATention (unseen tissue) | 0.441 | 0.637 |
| Linear lasso (pooled) | 0.366 | 0.584 |
| GATention (within tissue) | 0.355 | 0.548 |
| Linear lasso (within tissue) | 0.267 | 0.502 |

A linear combination of modules explains less than GATention. The coefficients below show which modules move together with the proteins; they are descriptive.

### Ribosomal proteins follow the ribosome module, not their own RNA

| Protein | Own module | ρ | Own-RNA coefficient (within tissue) | Strongest within-tissue effects |
|---|---|---|---|---|
| RPS9 | M120 | 0.281 | 0.00 | M107 −0.12, M282 −0.07, M257 −0.06 |
| RPL15 | M120 | 0.294 | 0.00 | M107 −0.16, **M120 +0.12**, M69 +0.06 |
| RPS24 | M54 | 0.301 | 0.00 | M284 −0.07, M257 −0.06, M282 −0.06 |
| RPS10 | M120 | 0.336 | 0.05 | **M120 +0.09**, M247 −0.07, M257 −0.06 |
| RPL3 | M120 | 0.351 | 0.05 | M107 −0.16, M275 +0.06, M87 −0.06 |
| RPL27 | M120 | 0.355 | 0.00 | M107 −0.14, **M120 +0.11**, M59 +0.05 |
| SAFB2 | M19 | 0.331 | 0.28 | M178 −0.14, M46 +0.14, M235 −0.11 |
| PTBP1 | M265 | 0.335 | 0.29 | M183 +0.07, M98 −0.07, M223 +0.04 |

- Within tissue, module 120 RNA is selected with a **positive** sign for **47 of 75** failure proteins (mean coefficient +0.09, never negative).
- The own-RNA coefficient of ribosomal proteins is mostly **0**. Their amount is linked to the RNA level of the whole ribosome module (the shared factor), not to their own mRNA. This is the linear-model view of the shared residual in section 4.
- The mean level of the 29 module-120 proteins (within tissue) correlates r = 0.30 with module-120 RNA, and a linear module model reaches out-of-fold ρ 0.26. The rest is not explained by RNA.

### Modules that lower failure proteins

| Module | Representative genes | Failure proteins lowered / raised | Interpretation |
|---|---|---|---|
| module 247 | RPL12P5, HMGB1P18 (pseudogenes) | 40 / 6 | Ribosomal pseudogene RNA |
| module 257, 282 | MT pseudogenes, FAUP2, RN7SL pseudogenes | 29 / 5, 25 / 8 | Pseudogene and repeat RNA |
| module 107 | PARD6A, GPM6B, SBK1 | −0.12 to −0.21 on RPS9, RPL15, RPL3, RPL27 | Negative effect on ribosomal proteins |
| module 61 | VGLL1, UPK2, SCEL (IL-36 pathway) | 24 / 7 | Squamous / urothelial lineage |
| module 95 | SPRR, LCE (cornified envelope) | 25 / 7 | Squamous differentiation |
| module 13 | EIF2S1, YY1, ACIN1 | 25 / 2 | Translation initiation / transcription |

- The ribosome module (+) and ribosomal pseudogene modules (−) are selected together. Pseudogene RNA may correct quantification distortion of the parent genes (for example multi-mapping reads). This supports the design choice of **keeping non-coding genes and pseudogenes in the graph**.
- Squamous / urothelial differentiation modules (61, 95) lower failure proteins, which are mostly translation and splicing machinery. This fits the idea that more differentiated cells make less protein-synthesis machinery.

---

## 10. Conclusions

1. **The translation machinery module (module 120) is the module GATention relies on most** (largest θ, top knock-out Δρ), and at the same time **its own proteins are the hardest to predict**. Ribosomal protein amounts seem to be set by a complex-wide shared factor rather than by each protein's mRNA.
2. **Failures come from a protein-level shared factor, not from missing modules.** Residuals within a complex move together, and module RNA cannot fill the gap.
3. **Lineage marker modules** (neuronal, immune, olfactory, epithelial) mildly mislead predictions in other lineages.

### Suggested Improvements

| Direction | Idea |
|---|---|
| Complex-level prediction | For modules with large shared residuals (module 120, 49, 235), predict a shared complex factor plus protein-specific deviations (multi-output kernels, protein–protein covariance) |
| RNA proxies for the shared factor | Test rRNA processing, mTOR/MYC targets and ribosome biogenesis genes (RRS1, HEATR1, PES1) non-linearly; linear module scores did not explain it |
| Lineage-aware attention | Let θ depend on the cell line's own module scores so lineage modules switch off in other lineages |
| Shrink harmful modules | Add a prior that lowers θ for modules 4, 16, 27, 5, 110 and 172 |
| RNA quality control | Drop samples like MZ1-PC before training |

### Limitations

- The pilot panel has 300 proteins, mostly abundant housekeeping proteins; only 43 modules hold ≥ 3 of them, so the own-module test has low power. The analysis should be repeated on the 8,294-protein Sanger data.
- Knock-out removes a contribution without refitting; a model retrained without the module may differ.
- Residual analyses cover linear, within-tissue associations only; between-tissue differences and non-linear effects are not tested.

## Files in This Branch

| File | Description |
|---|---|
| `reason_finding.ipynb` | Full notebook with outputs |
| `reason_finding_protein_table.tsv` | Per protein: ρ, RMSE, group, `rho_adjusted`, confounders, strongest residual module, rescue result |
| `reason_finding_module_table.tsv` | Per module: hub genes, mean θ, variance share, Δρ statistics, residual links, verdict, Enrichr terms |
| `reason_finding_enrichr.tsv` | Cached Enrichr results (GO BP 2023, Reactome 2022) |
| `reason_finding_line_context.tsv` | Per cell line: failure / success error, tissue, cancer type, tissue status, growth, sample site, most misleading module |
| `reason_finding_linear_effects.tsv` | Pooled and within-tissue lasso effects for the 75 failure proteins |
| `figures/reason_*.png` | Figures shown above |

## Not Included (size)

`reason_finding_oof.npz` (311 MB) and `reason_finding_reverse.npz` (160 MB) exceed GitHub's 100 MB file limit. The notebook recomputes them when they are missing (about 1 hour each). The notebook also reads the pilot matrices from an external path (`pilot_root`); update it before running.
