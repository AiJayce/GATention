# Biological Finding

Notebook: [`reason_finding.ipynb`](reason_finding.ipynb)

**Question:** which gene network modules help protein prediction, which ones hurt it, and why are some proteins hard to predict?

GATention predicts each protein as an **exact sum of module contributions**. This notebook uses that property to link prediction failures to network modules, and traces single-cell-line errors back from protein → module → gene → GAT neighbour.

> "Helps" and "hurts" refer to **prediction**, not to biological regulation of translation. Interpretations in 3-4 and later are hypotheses.

## 3-1. Setup

| Item | Description |
|---|---|
| Data | Pilot panel: 923 cell lines × 36,366 genes (log2 TPM + 1), 300 protein z-scores, 28 tissues |
| Analysis cell lines | 790 (Train + Validation of the GATention notebook); the 133 Test lines are not used |
| Folds | Tissue-grouped `GroupKFold(5)`: each tissue is in exactly one fold, so every fold is an unseen-tissue test |
| Model | GATention, same code and network files as the Benchmark branch; β and shared settings are refitted inside each fold |
| Output | Out-of-fold prediction for every cell line, plus each module's additive contribution $\theta_{pm} K_m c_p$ |

| Section | View | Question |
|:---:|---|---|
| 6 | Module knock-out | Does removing a module's contribution make the prediction worse (helps) or better (hurts)? |
| 7 | Residual–module association | Does what the model missed (observed − predicted) move with a module's RNA within tissue? |
| 7-1 | Own module and shared residual | Do failure proteins cluster in a module? Do residuals of the same module move together? |
| 8 | Module rescue | Does adding module scores recover failure proteins on unseen tissues? |
| 9 | Linear vs MLP explanation | Can protein–module links (network position, attention, co-variation) explain performance? |
| 12 | Reverse attention | Which module → gene → GAT neighbour produced a cell line's error? Which cell lines have large errors? |
| 14 | Linear effects | Within tissue, which module's RNA raises or lowers failure proteins? |

---

## 3-2. Failure Proteins

<img src="figures/reason_protein_performance.png" width="100%" alt="Per-protein performance" />

- Out-of-fold (unseen tissue) per-protein ρ: median **0.591** (IQR 0.505–0.673); RMSE median 0.837.
- **Failure group** = lowest-ρ quartile: **75 proteins** with ρ ≤ 0.505. 63 of them are also in the highest-RMSE quartile (Spearman(ρ, RMSE) = −0.95).
- The worst proteins are **ribosomal proteins** (RPS9, RPL15, RPS24, RPS10, RPL3, RPL27 …), **spliceosomal snRNPs** (SNRPA, SNRPC, SNRNP70) and RNA-binding proteins (PTBP1, SAFB2).

### Confounders Unrelated to Modules

<img src="figures/reason_confounders.png" width="100%" alt="Confounders" />

| Property | Spearman with ρ | Failure median | Success median | Mann–Whitney p |
|---|---|---|---|---|
| Cognate RNA–protein ρ | **0.72** | 0.22 | 0.40 | < 1e-4 |
| Protein tissue η² | **0.55** | 0.14 | 0.24 | < 1e-4 |
| Cognate RNA mean | −0.05 | 7.16 | 7.02 | 0.29 |
| Protein \|skewness\| | −0.04 | 0.54 | 0.60 | 1.00 |
| Cognate GAT edge mass | −0.03 | 1.75 | 1.66 | 0.31 |

These properties explain 67% of the variance of ρ (5 × 5-fold CV). Failure proteins track their own RNA only half as well as success proteins. The residual `rho_adjusted` is used as the target in 3-6.

---

## 3-3. Module Knock-out: Helps vs Hurts

<img src="figures/reason_module_knockout.png" width="100%" alt="Module knock-out" />

$$
\Delta\rho_{pm} = \rho_p(\text{full}) - \rho_p(\text{without module } m)
$$

$\Delta\rho > 0$ means the module helps protein $p$; $\Delta\rho < 0$ means the protein is predicted better without it. No refitting is done.

- Removing one module changes ρ by only 0.0002 on average (maximum 0.022). Module kernels carry a median **14%** of the prediction variance; the rest comes from the top-750 and cognate / GAT-neighbour kernels.
- **73 modules help, 109 hurt** (Wilcoxon, BH q < 0.05); 91 act differently on failure and success proteins (q < 0.1).

| Role | Modules | Interpretation |
|---|---|---|
| **Helps** | module 120 (ribosome, largest θ = 2.0), 20 (cell cycle), 59 (extracellular matrix), 78 / 21 (mRNA processing) | Global cell state: proliferation and translation capacity |
| **Hurts** | module 4 (neuronal), 16 (olfactory receptors), 27 (B cell / immune), 5 (ribosomal pseudogenes), 110 (intestinal mucus), 172 (MHC-I antigen processing) | Lineage marker modules pull in the wrong neighbours on unseen tissues |
| **Failure-specific** | module 35, 2, 58, 235 (ER stress / UPR) | Hurt failure proteins more than success proteins |

---

## 3-4. Failures Concentrate in the Ribosome Module

<img src="figures/reason_own_module.png" width="100%" alt="Own module and shared residuals" />

- Of the 43 modules that hold ≥ 3 panel proteins, only **module 120** (cytoplasmic translation / ribosome; Reactome *Eukaryotic Translation Elongation*, q = 2.5e-129) is enriched for failures: **16 of 29** member proteins fail (55% vs 25% overall; Fisher q = 0.010).
- Within tissue, the GATention residuals of module-120 proteins move together strongly (mean r **0.59** vs 0.11 for proteins in different modules).
- Protein–protein correlation (0.61) is higher than RNA–RNA correlation (0.44) in module 120.

**Interpretation:** ribosomal proteins are assembled into a stoichiometric complex. Their levels seem to follow a shared "total ribosome" factor rather than each protein's own mRNA, with excess free subunits degraded. That factor is at the protein level and is not visible in RNA.

---

## 3-5. Did the Model Miss Module Signals?

<p>
<img src="figures/reason_residual_modules.png" width="100%" alt="Residual vs module scores" />
<img src="figures/reason_module_rescue.png" width="100%" alt="Module rescue" />
</p>

Mostly no.

- **Residual association (7):** only 6 of 101,100 protein–module pairs are significant within tissue (BH q < 0.05). No module is linked to failure residuals more than to success residuals.
- **Rescue (8):** a ridge on 337 module scores fitted on other folds and added to GATention makes things slightly worse: median ρ 0.591 → 0.589 within tissue, and 0.591 → 0.569 without tissue centring. No protein improves by more than 0.02.

GATention has already used the linear information in module RNA.

---

## 3-6. Explaining Protein Performance from Module Links

<img src="figures/reason_explain_rho.png" width="100%" alt="Explaining rho" />

| Features | Elastic net CV R² | MLP CV R² |
|---|---|---|
| Network (1-hop and 2-hop GAT edge mass) | −0.03 | −1.06 |
| Attention θ | 0.00 | −0.65 |
| **Co-variation r (protein–module score)** | **+0.15** | −0.05 |
| All | +0.07 | −0.61 |

- After removing the confounders, how a protein co-varies with module expression explains about 15% of its performance.
- Network position and attention do not explain performance.
- With only 300 proteins, the MLP overfits every feature set, and its module importance does not agree with the elastic net (Spearman −0.04). Interpretation therefore uses the linear model.

---

## 3-7. Module Verdicts and Functional Annotation

<img src="figures/reason_module_map.png" width="70%" alt="Module map" />

| Verdict | Modules |
|---|---|
| Neutral | 121 |
| Hurts prediction | 109 |
| Failure-specific effect | 91 |
| Helps prediction | 73 |
| Failures concentrated (own module) | 1 (module 120) |

31 notable modules were annotated with Enrichr (GO Biological Process 2023, Reactome 2022); 21 have a term with adjusted p < 0.05.

| Module | Verdict | Top terms |
|---|---|---|
| module 120 | failures concentrated | Eukaryotic Translation Elongation (q = 2.5e-129); Cytoplasmic Translation (q = 6.2e-128) |
| module 265 | neutral | mRNA Splicing via Spliceosome (q = 1.4e-17) |
| module 19 | neutral | Complex I Biogenesis; Respiratory Electron Transport |
| module 29 | hurts | Metabolism of RNA; mRNA Splicing |
| module 73 | helps | Signaling by BRAF and RAF1 Fusions; Oncogenic MAPK Signaling |
| module 235 | hurts; failure-specific | Unfolded Protein Response (q = 2.1e-11) |

<img src="figures/reason_failure_examples.png" width="100%" alt="Failure examples" />

---

## 3-8. Reverse Attention: Tracing Errors per Cell Line

The forward model goes **protein → module attention θ → module kernel → prediction**. This section goes backwards from one cell line's error.

| Level | Decomposition | Exact? |
|---|---|---|
| Module | $z_{\text{pred}} = \sum_m \text{part}_m + \text{non-module kernels}$; harm $= \lvert e\rvert - \lvert e + \text{part}_m\rvert$ | Exact additive split |
| Gene | $\text{part}_{pm}(n) = \frac{\theta_{pm}}{s}\sum_{g\in m}\left(F_{ng} W^F_{pg} + H_{ng} W^H_{pg}\right)$ (RNA part + GAT-view part) | Exact (max difference 1e-5) |
| GAT neighbour | Attention the trained GAT gives each neighbour when re-predicting the gene in that cell line | The GAT's actual attention |

Errors are measured in the model's own rank-Gauss space, $e = z_{\text{obs}} - z_{\text{pred}}$ (positive = under-predicted).

### Module Level

<img src="figures/reason_reverse_modules.png" width="100%" alt="Reverse attention: modules" />

- Removing the single most misleading module shrinks a cell line's error by a median of only **12%** (90th percentile 73%). Most errors come from information the model does not have, which agrees with the shared residual in 3-4.
- The non-module kernels (top-750 and cognate) are the most misleading part in 38% of (cell line, protein) pairs. They are also the most helpful on average: the largest component is also wrong by the most when it is wrong.
- Leiden modules that mislead most often: epithelial module 3 (7%), ribosome module 120 (3.5%), module 13, neuronal module 4, immune module 27, complex I module 19 and cell-cycle module 20.

### Cell-line Context

<img src="figures/reason_reverse_line_context.png" width="100%" alt="Cell-line context" />

| Annotation | η² | Kruskal p | p after removing tissue means |
|---|---|---|---|
| Tissue | 0.089 | < 1e-4 | – |
| Cancer type | 0.104 | < 1e-4 | 0.55 |
| Sample site | 0.018 | 0.010 | 0.55 |
| Growth (adherent / suspension) | 0.003 | 0.063 | 0.24 |
| Tissue status (primary / metastasis) | 0.003 | 0.20 | 0.55 |

Once tissue is accounted for, primary vs metastasis, growth mode and sample site add nothing.

**Lineage marker modules mislead other lineages:**

| Misled tissues | Misleading module |
|---|---|
| Haematopoietic and lymphoid, lung | Neuronal module 4 (lung includes neuroendocrine small-cell lung cancer) |
| Stomach, large intestine, breast, oesophagus | Epithelial module 3 |
| Liver, pancreas, peripheral nervous system, bladder | Ribosome module 120 |
| Haematopoietic and lymphoid | Olfactory module 16, immune module 27 |

### Case Study: Module → Gene → GAT Neighbour

<img src="figures/reason_reverse_case_RPS24.png" width="100%" alt="RPS24 case" />

RPS24 is under-predicted in the small-cell lung cancer line NCI-H847:

- **Module:** neuronal module 4 misled the prediction most.
- **Genes:** within it, neuroendocrine markers (BEX1, SYP, CHGB, GNG4) pulled the prediction down.
- **GAT neighbours:** the GAT view of BEX1 was built mainly from BEX4, PTPRN and SNAP91 in that line.

The neuroendocrine "similarity" was the wrong information for ribosomal protein levels. Further cases: [`RPS9`](figures/reason_reverse_case_RPS9.png), [`SNRPA`](figures/reason_reverse_case_SNRPA.png).

### Data Quality Issue Found: MZ1-PC

The pancreatic line MZ1-PC has a mean error of about 3.2 on both failure and success proteins, more than 4 times the typical 0.7. Its RNA is broken: 36,307 of 36,366 genes have TPM < 1 (typical: 22,837), its expression pattern correlates 0.06 with other lines (typical: 0.88), and its ribosome-module RNA z is −12. Its proteins look normal (mean z 0.10). This sample should be excluded from training and evaluation.

---

## 3-9. Modules with Linear Effects on Protein Level

<img src="figures/reason_linear_effects.png" width="100%" alt="Linear effects" />

Per protein, a lasso fits protein ~ cognate RNA + 337 module RNA scores (all rank-Gauss transformed), both pooled and within tissue.

| Median | Failure | Success |
|---|---|---|
| GATention ρ (unseen tissue) | 0.441 | 0.637 |
| Linear lasso ρ (pooled) | 0.366 | 0.584 |
| GATention ρ (within tissue) | 0.355 | 0.548 |
| Linear lasso ρ (within tissue) | 0.267 | 0.502 |

**Ribosomal proteins follow the ribosome module, not their own RNA.** Within tissue, module 120 RNA is selected with a positive sign for 47 of 75 failure proteins (mean coefficient +0.09, never negative). The cognate RNA coefficient is mostly 0 for ribosomal proteins (RPS9, RPL15, RPS24, RPL27, RPS13 …).

| Module | Representative genes | Failure proteins lowered / raised | Interpretation |
|---|---|---|---|
| module 247 | RPL12P5, HMGB1P18 | 40 / 6 | Ribosomal pseudogene RNA |
| module 257, 282 | MT pseudogenes, FAUP2, RN7SL pseudogenes | 29 / 5, 25 / 8 | Pseudogene and repeat RNA |
| module 61 | VGLL1, UPK2, SCEL (IL-36 pathway) | 24 / 7 | Squamous / urothelial lineage |
| module 95 | SPRR, LCE (cornified envelope) | 25 / 7 | Squamous differentiation |
| module 13 | EIF2S1, YY1, ACIN1 | 25 / 2 | Translation initiation / transcription |

- The ribosome module (+) and ribosomal pseudogene modules (−) are selected together. Pseudogene RNA may correct quantification distortion of the parent genes (for example multi-mapping reads). This supports keeping non-coding genes and pseudogenes in the graph.
- Squamous / urothelial differentiation modules lower failure proteins (mostly translation and splicing machinery), consistent with differentiated cells making less protein-synthesis machinery.
- The mean level of the 29 module-120 proteins correlates r = 0.30 with module-120 RNA within tissue, and a linear module model reaches out-of-fold ρ 0.26. The rest is not explained by RNA.

---

## 3-10. Conclusions

1. **The translation machinery module (module 120) is the module GATention uses most** (largest θ, top knock-out Δρ), and at the same time **its own proteins are the hardest to predict**.
2. **Failures come from a protein-level shared factor, not from missing modules.** Residuals of the same complex move together, and module RNA cannot fill the gap.
3. **Lineage marker modules** (neuronal, immune, olfactory, epithelial) mildly mislead predictions in other lineages.

### Suggested Improvements

- **Complex-level prediction:** split modules with large shared residuals (module 120, 49, 235) into a shared complex factor plus protein-specific deviations (for example multi-output kernels).
- **RNA proxies for the shared factor:** test rRNA processing, mTOR/MYC targets and ribosome biogenesis genes (RRS1, HEATR1, PES1) non-linearly.
- **Lineage-aware module attention:** let θ depend on the cell line's module scores so lineage modules switch off in other lineages.
- **RNA quality control:** drop samples like MZ1-PC before training.
- **Shrink harmful modules:** add a prior that lowers θ for modules 4, 16, 27, 5, 110 and 172.

### Limitations

- The pilot panel has 300 proteins, mostly abundant housekeeping proteins; only 43 modules hold ≥ 3 of them. The analysis should be repeated on the 8,294-protein Sanger data.
- Knock-out removes a contribution without refitting; a model retrained without the module may differ.
- Residual analyses cover linear, within-tissue associations only.

## Files in This Branch

| File | Description |
|---|---|
| `reason_finding.ipynb` | Full notebook with outputs |
| `reason_finding_protein_table.tsv` | Per-protein ρ, RMSE, group, confounders, residual links and rescue results |
| `reason_finding_module_table.tsv` | Per-module θ, variance share, Δρ statistics, verdict and Enrichr terms |
| `reason_finding_enrichr.tsv` | Cached Enrichr results (GO BP 2023, Reactome 2022) |
| `reason_finding_line_context.tsv` | Per-cell-line failure error with tissue, cancer type, growth and sample site |
| `reason_finding_linear_effects.tsv` | Within-tissue and pooled lasso effects for the failure proteins |
| `figures/reason_*.png` | Figures shown above |

## Not Included (size)

`reason_finding_oof.npz` (311 MB) and `reason_finding_reverse.npz` (160 MB) exceed GitHub's 100 MB file limit. The notebook recomputes them when they are missing (about 1 hour each). The notebook also reads the pilot matrices from an external path (`pilot_root`); update it before running.
