# GATention Model

Notebook: [`trans2prot_eda.ipynb`](trans2prot_eda.ipynb)

This branch describes the whole modelling pipeline on the Sanger Cell Model Passports data, from data profiling to the final protein predictor **GATention**. Every number below comes from the saved run of the notebook.

```mermaid
flowchart LR
    A[RNA-seq<br/>log1p TPM] --> B[Candidate graph<br/>top-16 correlated genes]
    B --> C[Gated GATv2<br/>masked reconstruction]
    C --> D[Edge score<br/>gate × correlation<br/>top-4 per gene]
    D --> E[Leiden modules<br/>γ = 10, 336 modules]
    C --> F[Cell-specific GAT view<br/>each gene re-predicted<br/>from its neighbours]
    A --> G[Module kernels<br/>RNA + GAT view]
    F --> G
    E --> G
    D --> H[Module attention θ<br/>4 GAT-graph features]
    G --> I[Kernel ridge per protein<br/>rank-Gauss targets]
    H --> I
    I --> J[Protein abundance]
```

| Step | Notebook section | What it produces |
|:---:|---|---|
| 0 | EDA | Missingness, ID overlap, heatmaps, Shannon entropy, gene biotypes |
| 1 | 1. Split and RNA filtering | Fixed Train / Validation / Test split (1,096 / 235 / 235 cell lines), 36,359 graph genes |
| 2 | 2. Candidate graph | 499,483 candidate edges |
| 3 | 3. Gated GATv2 (+ 3-1, 3-2, 3-3 checks) | Trained network model `gat_grn_model.pt` |
| 4 | 4. Edge selection | 119,415 network edges `gat_grn_edges.tsv` |
| 5 | 5. Leiden resolution (+ 5-1 validation) | 336 modules `gat_grn_modules.tsv` |
| 6 | 6. Network view | Network figure |
| 7–10 | Module scores → attention → MLP | Intermediate model (Validation ρ 0.356) |
| 10-2 | **GATention** | Final model (Validation ρ **0.419**) |
| 11–13 | Validation metrics | Pooled ρ 0.891, RMSE 0.798 |

---

## 0. Data Profiling

| Dataset | Size | Notes |
|---|---|---|
| RNA-seq `rnaseq_all_20260323.csv.gz` | 78.8 M long-format rows; 1,898 models × 41,145 genes | Broad (dataset 29) + Sanger (22, 30); `rsem_tpm` 0.4% missing; 6.1 M rows flagged `duplicate = t` |
| Proteomics `Protein_matrix_averaged_20250211.tsv` | 948 cell lines × 8,453 proteins | 38.6% missing; intensity range −5.4 to 15.7 |
| DepMap 23Q4 `OmicsExpressionProteinCodingGenesTPMLogp1_23Q4.csv` | 1,479 models × 19,193 protein-coding genes | No missing values; used only for comparison |
| `model_list_latest.csv.gz` | 1,984 models × 51 columns | Tissue, cancer type, growth, sample site |
| `gene_identifiers_latest.csv.gz` | 42,475 genes | Sanger gene ID ↔ HGNC symbol ↔ UniProt |

**Linking the datasets**

| Overlap | Count |
|---|---|
| RNA-seq ∩ proteomics cell lines | **923** |
| Proteomics proteins mapped to an RNA gene | 8,468 (20 accessions without a gene, 18 with several) |
| DepMap 23Q4 models mapped to a single Sanger model | 1,311 |

**Expression profile.** Each dataset gets a cell line × gene heatmap (gene-wise z-score, cell lines grouped by tissue), the per-line distribution, missing genes per line and the Shannon entropy of each line's expression ($H = -\sum_i p_i \log_2 p_i$, $p_i = x_i / \sum x$). The row/column IDs of the heatmaps are saved in `*_cell_line_heatmap.{rows,columns,entropy}.tsv`.

<img src="figures/gatention/eda_rnaseq_heatmap.png" width="100%" alt="RNA-seq heatmap" />

| | Latest RNA-seq | DepMap 23Q4 |
|---|---|---|
| Cell lines × genes | 1,566 × 41,145 | 1,311 × 19,193 |
| Missing genes per line | 23–4,706 | 0 |
| Median Shannon entropy | 13.74 bits | 13.47 bits |

Only **47.2%** of the RNA-seq genes are protein coding (GENCODE v49): 52.4% are lncRNAs, pseudogenes and other biotypes, and 0.4% are unresolved. These non-coding genes are kept on purpose (step 1).

---

## 1. Split and RNA Preprocessing

The RNA cell lines are split once, by cell-line ID, into **Train / Validation / Test = 70 / 15 / 15%** (seed 6283). The graph, the GAT, the module scores, the attention model and every protein model share this split. All statistics (correlations, means, SDs) come from Train only.

$$
x_{cg} = \log\left(1+\mathrm{TPM}_{cg}\right), \qquad
\tilde{x}_{cg} = \mathrm{clip}\left(\frac{x_{cg}-\mu_{t(c),g}}{\max(\sigma_g,\,0.1)},\,-10,\,10\right)
$$

$\mu_{t(c),g}$ is the Train mean of gene $g$ in the tissue $t(c)$ of cell line $c$ (Train global mean for tissues absent from Train), and $\sigma_g$ is the Train SD after tissue centring.

| Choice | Reason |
|---|---|
| log1p(TPM) | Raw TPM lets a few extreme cell lines dominate the correlations |
| Tissue centring for the graph | Stops tissue identity from creating gene–gene correlation |
| SD floor 0.1 and ±10 clipping | Near-constant Train genes (SD down to 0.004) gave Validation z-scores up to 861; the mean Validation z² fell from 1.51 to 0.79, while core genes barely changed (0.982 → 0.977) |
| No expression or biotype filter | Lets the GAT itself decide whether lncRNAs and pseudogenes are useful neighbours |

Only two conditions are applied: the gene is observed in every Train cell line (36,417 genes), and it varies in Train. This leaves **36,359 graph genes**. A value of 0 is an observation; true missing values in Validation/Test are masked.

---

## 2. Candidate Gene Graph

Gene profiles across Train cell lines are centred and normalised, and all gene–gene Pearson correlations are computed on the GPU in blocks. Each gene is linked to its **16 most positively correlated genes**, and an edge chosen by either side is kept in both directions.

| Result | Value |
|---|---|
| Graph genes | 36,359 |
| Undirected candidate edges | 499,483 |
| Candidates per gene (median) | 20 |
| Isolated genes | 0 |

The candidate graph only limits which edges the GAT can use. The final network is decided by the GAT's learned edge gates.

---

## 3. Gated GATv2 Network Learning

### Task

Each cell line is one sample. In every Train cell line, **25% of the observed genes are masked**, and the model reconstructs the masked values from their candidate neighbours. Cell-line ID and tissue are not inputs, so the model applies unchanged to new cell lines.

### Architecture

For gene $i$ in a cell line, the input feature is $f_i = [\,x_i \cdot (1-h_i),\ h_i,\ e_i\,]$, where $h_i$ is the mask flag and $e_i \in \mathbb{R}^{16}$ is a learned gene embedding.

$$
s^{(k)}_{ij} = a_k^{\top}\,\mathrm{LeakyReLU}_{0.2}\left(W^{(k)}_{\mathrm{src}} f_j + W^{(k)}_{\mathrm{tgt}} e_i\right)
\qquad \text{(GATv2 score, head } k\text{)}
$$

$$
\alpha^{(k)}_{ij} = \frac{g_{ij}\,\mathbb{1}[j\ \text{visible}]\,\exp\left(s^{(k)}_{ij}\right)}
{\sum_{l \in N(i)} g_{il}\,\mathbb{1}[l\ \text{visible}]\,\exp\left(s^{(k)}_{il}\right) + \exp\left(b^{(k)}_i\right)},
\qquad g_{ij} = \sigma(\phi_{ij}),\quad b^{(k)}_i = w_k^{\top} e_i
$$

$$
\hat{x}_i = \mathrm{MLP}\left(\left[\ \textstyle\sum_{j} \alpha^{(1)}_{ij} V^{(1)} f_j\ \|\ \cdots\ \|\ \sum_{j} \alpha^{(4)}_{ij} V^{(4)} f_j\ \|\ e_i\ \right]\right)
$$

| Component | Setting | Role |
|---|---|---|
| GATv2 attention | 4 heads × 8 channels | The score depends on both the neighbour's current value and the target gene, so the same neighbour gets different weights in different cell lines |
| Gene embedding $e_i$ | 16-dim, learned | Gene identity |
| Sink $b_i$ | One logit per head per gene | A "use no neighbour" option. Switching edges off cannot leak weight back to other edges through softmax renormalisation |
| Edge gate $g_{ij}$ | Learned logit per candidate edge, initialised at 2 (g ≈ 0.88) | Multiplies the attention; an L1 penalty switches unhelpful edges off |
| Readout | Linear(32 + 16 → 32) → GELU → Linear(32 → 1) | Predicts the masked value |

### Training

$$
\mathcal{L} = \frac{1}{|M|}\sum_{(c,i)\in M}\left(\hat{x}_{ci} - x_{ci}\right)^2 + 0.02\cdot \overline{g}
$$

| Setting | Value |
|---|---|
| Optimiser | AdamW, lr 0.003, weight decay 1e-4 (gates: lr 0.03, no weight decay) |
| Batch | 8 cell lines (2 micro-batches of 4, gradient accumulation) |
| Steps | 2,500, evaluated every 250 |
| Checkpoint | Lowest masked MSE on Validation cell lines with a fixed mask (seed 578) |
| Hardware | One GPU, peak memory 3.7 GiB |

| Step | Train MSE | Validation MSE | Mean gate |
|---|---|---|---|
| 250 | 0.432 | 0.474 | 0.814 |
| 1,000 | 0.374 | 0.461 | 0.603 |
| 2,500 (best) | 0.360 | **0.453** | 0.428 |

Final edge gates: median 0.342; 39.8% above 0.5.

**Edge score** $= g_{ij} \times r_{ij}$ (learned gate × Train correlation). It measures how much an edge helps reconstruction. It does not imply regulatory direction or causality.

### 3-1. Network Validation

<img src="figures/gatention/gat_network_validation.png" width="100%" alt="GAT network validation" />

Three networks that keep 4 neighbours per gene from the same candidate graph are compared.

| Network | Edges | Masked MSE (GAT predictor) | Masked MSE (neighbour average) | Validation RNA r (median) | Share r > 0.3 | Protein r (median) |
|---|---|---|---|---|---|---|
| **GAT** (gate × correlation) | 119,415 | **0.508** | **0.527** | 0.383 | 0.627 | 0.123 |
| Correlation top-4 | 125,435 | 0.519 | 0.544 | 0.416 | 0.673 | 0.126 |
| Random top-4 of candidates | 135,472 | 0.579 | 0.586 | 0.330 | 0.553 | 0.111 |
| Random gene pairs | – | – | – | 0.031 | – | 0.025 |

| Check | Result |
|---|---|
| GAT beats the gene mean on Validation (0.453 vs 0.785) | PASS |
| GAT beats correlation-weighted neighbours (0.453 vs 0.502) | PASS |
| GAT edges reconstruct better than correlation top-4 (GAT predictor) | PASS |
| GAT edges reconstruct better than correlation top-4 (neighbour average) | PASS |
| GAT edges replicate in Validation RNA (> random + 0.1) | PASS |
| GAT edges co-vary at the protein level beyond random pairs | PASS |

The GAT's pairwise correlation is slightly lower than correlation top-4 because it picks neighbours that add **non-redundant** information. Edge gates agree with attention (Spearman 0.82), and only 13.9% of edges get attention within ±20% of uniform. The previous GATv1 network had 99% of its attention there and was effectively the same as correlation top-4 (rank correlation 0.986).

### 3-2. Collapse Check

Like posterior collapse in a VAE, a GAT can ignore its neighbours and output a fixed value per gene. This is checked on Validation masks.

| Check | Result | Criterion | |
|---|---|---|---|
| Uses neighbour messages | MSE 0.453 vs embedding-only 0.787 | < 80% of embedding-only | PASS |
| Depends on the input cell line | Neighbours from another cell line: MSE 1.165 | > 20% increase | PASS |
| Attention not collapsed to the sink | Sink fraction median 0.192 (90th pct 0.403) | < 0.9 | PASS |
| Predictions vary across cell lines | Variance ratio median 0.508 | > 0.1 | PASS |
| Predictions track actual values | Per-gene r median 0.634 | > 0.2 | PASS |

**Genes that are not predicted (r < 0.1, 3,286 genes, 9%)**

| | r < 0.1 | r ≥ 0.1 |
|---|---|---|
| Pseudogene share | **53%** | 24% |
| Protein-coding share | 16% | 57% |
| Median share of Train lines with TPM ≥ 1 | **0%** | 17% |
| Train SD below the 0.1 floor | 85% | 25% |
| Strongest neighbour r (median) | 0.48 | 0.58 |

These are genes with almost no variation to predict, not a failure of the network.

### 3-3. Gene Filter Comparison

The same GAT is trained on all genes and on a filtered gene set (TPM ≥ 1 in ≥ 10% of Train lines). Errors are compared on the **shared core genes with identical Validation masks**, so the only difference is whether extra genes are available as neighbours.

| Core genes | All edges: all genes | All edges: filtered | Top-4 edges: all genes | Top-4 edges: filtered |
|---|---|---|---|---|
| All core | **0.4825** | 0.4957 | **0.5514** | 0.5630 |
| Protein coding | **0.4786** | 0.4898 | **0.5490** | 0.5586 |
| lncRNA | **0.5228** | 0.5485 | **0.5917** | 0.6156 |
| Pseudogene | **0.4271** | 0.4456 | **0.4827** | 0.4992 |

| Neighbour biotype (all-gene graph) | Share of candidates | Share of attention |
|---|---|---|
| Protein coding | 87.9% | 87.0% |
| lncRNA | 7.1% | 8.1% |
| Pseudogene | 4.3% | 4.4% |

Adding non-coding genes lowers the core-gene error by 1–3%, and non-coding neighbours receive attention in proportion to (or above) their share of the candidates.

---

## 4. Edge Selection

Each gene keeps the **4 neighbours with the highest edge score**. Edges chosen from either side are merged into one undirected edge with the higher score.

| Result | Value |
|---|---|
| GAT network edges | 119,415 of 499,483 candidates |
| Correlation-only network (comparison) | 125,435 edges |
| Edge Jaccard, GAT vs correlation | 0.365 |
| Adjusted Rand index of Leiden partitions (γ = 1) | 0.352 |

---

## 5. Leiden Resolution Selection

Each Leiden resolution γ is scored by three numbers.

| Metric | Definition |
|---|---|
| Stability | Mean ARI between the partition and 15 perturbed partitions (8 graphs with 10% of edges removed, 7 reseeded runs) |
| Coherence gain | Size-weighted mean within-module correlation on **Validation** cell lines minus that of size-matched random modules (≤ 200 genes sampled per module) |
| Largest module fraction | Share of graph genes in the largest module |

**Selection rule**
1. Keep resolutions whose largest module holds ≤ 10% of the genes. A giant module turns its module score into an average of thousands of genes.
2. Among them, keep those with stability ≥ 90% of the best.
3. Pick the one with the highest coherence gain.

Coherence keeps rising with γ, so it cannot choose by itself; the stability condition stops over-splitting. About 400 Leiden runs are computed in parallel.

<img src="figures/gatention/leiden_resolution.png" width="80%" alt="Leiden resolution selection" />

| γ | Modules | Largest | Stability | Coherence gain | Status |
|---|---|---|---|---|---|
| 0.25 | 66 | 55.6% | 0.767 | 0.051 | giant module |
| 0.75 | 51 | 20.4% | 0.745 | 0.084 | giant module (chosen by the previous rule) |
| 1 | 55 | 16.9% | 0.701 | 0.087 | giant module |
| 1.5 | 78 | 7.2% | 0.616 | 0.096 | eligible |
| 4 | 166 | 3.5% | 0.659 | 0.116 | eligible |
| 8 | 274 | 2.1% | 0.622 | 0.129 | eligible |
| **10** | **336** | **1.9%** | **0.630** | **0.134** | **selected** |
| 12 | 383 | 1.6% | 0.585 | 0.137 | unstable |
| 20 | 577 | 0.7% | 0.566 | 0.147 | unstable |

The selected partition has module sizes 3–675 genes; 21 groups (193 genes) are smaller than 20 genes.

### 5-1. Validation of the Selection Rule

The rule uses only RNA signals. It is checked with signals it never used. Test cell lines are not used.

| Check | Method | Result | |
|---|---|---|---|
| Downstream protein prediction | Ridge on module scores → protein (α by Train 5-fold CV); mean per-protein Validation Spearman | Giant-module γ: 0.270–0.295; **γ = 10: 0.335** | PASS |
| Cell-line bootstrap | 50 Validation resamples, difference vs γ = 10 | Giant-module γ: 95% CI entirely below 0; no eligible γ significantly better | PASS |
| Best over all γ | | γ = 16: 0.343 (selected within 0.01) | PASS |
| Random-module control | Same sizes, random genes | Leiden beats random at γ = 10 (+0.024, CI 0.017–0.031) | PASS |
| Protein co-variation | Within-module protein correlation gain (not used for selection) | Rank correlation with RNA coherence gain 0.99 | PASS |

| Rule | γ | Largest module | Ridge protein ρ | Protein co-variation gain |
|---|---|---|---|---|
| **This rule** | **10** | 1.9% | **0.335** | 0.042 |
| Previous rule (harmonic mean of stability and modularity) | 0.75 | 20.4% | 0.281 | 0.011 |
| Highest modularity | 1 | 16.9% | 0.295 | 0.021 |
| Highest stability | 0.25 | 55.6% | 0.270 | 0.008 |
| Highest coherence (no limits) | 20 | 0.7% | 0.342 | 0.047 |

- Above γ ≈ 24, Leiden modules are no better than random modules of the same size. The small extra performance there comes from more features, not from network structure.
- Changing the limits (largest module 5–15%, stability tolerance 90–95%) still selects γ = 10; a looser tolerance (80–85%) selects γ = 20 in the same flat region. Dropping the giant-module limit selects γ 0.75–4 and loses performance: it is the most important condition.

---

## 6. Network View

<img src="figures/gatention/gat_network.png" width="80%" alt="GAT network coloured by Leiden module" />

36,359 genes, 119,415 GAT-weighted edges and 336 Leiden modules (72,203 within-module and 47,212 between-module edges). Module centres are laid out from the module-level network, and each module is spread with a weighted force-directed layout. Positions are for visualisation only.

---

## 7–10. Intermediate Model: Module Attention → MLP

### 7. Module Scores

$$
S_{cm} = \frac{1}{|m|}\sum_{g\in m} \frac{\log(1+\mathrm{TPM}_{cg}) - \mu_g}{\max(\sigma_g, 0.1)}
$$

Train mean/SD, no tissue centring, observed genes only. 1,566 cell lines × 336 modules (range −21.0 to 12.3). Raw-TPM z-scores reached 71; log1p brings this down and improves every downstream model.

### 8–9. Cell-line Module Attention

| Component | Setting |
|---|---|
| Tokens | One per module: learned module embedding + its (masked) score → Linear + GELU |
| Query | The cell line's whole visible score profile and mask (672 → 96 → 48) |
| Attention | 4 heads × 12 dims, scaled dot product; masked modules excluded |
| Decoder | Concatenated head outputs (48) → 96 → 336, reconstructs masked scores |
| Training | 25% of observed modules masked; AdamW lr 0.002, wd 0.01; checkpoint by Validation masked MSE |

Best Validation masked MSE **0.419** vs 0.884 for the Train-mean baseline. The per-cell-line attention weights (heatmap in section 9) show which modules each cell line attends to.

### 10. Protein MLP

| Setting | Value |
|---|---|
| Input | Concatenated head outputs (48) + module scores (336) = 384 features |
| Output | 8,294 proteins (observed in ≥ 10 Train lines and variable) |
| Cell lines | 923 matched: 644 Train / 146 Validation / 133 Test |
| Selected by Train 4-fold CV | 1 × 512 hidden layer, input dropout 0.6, dropout 0.5, weight decay 1, 200 epochs |
| Ensemble | 5 seeds |

| Input | Train CV ρ | Validation ρ (ensemble) |
|---|---|---|
| Previous setup (mean attention weights, 2 × 128) | 0.287 | 0.311 |
| Attention head outputs only | 0.298 | 0.309 |
| Module scores only | 0.343 | 0.354 |
| **Attention heads + module scores** | 0.342 | **0.356** |
| Eigengene PC1–3 instead of the mean (10-1) | 0.353 | 0.361 |

The attention outputs add nothing beyond the module scores, and summarising modules by eigengenes instead of the mean helps only slightly. The remaining information seems to be gene-specific (the protein's own RNA and close neighbours), which motivated GATention.

---

## 10-2. GATention: Final Model

GATention keeps the GAT → Leiden → attention flow, but replaces the MLP with a **multiple-kernel ridge regression** whose kernel weights are a module attention.

### Kernel

For protein $p$ and cell lines $a, b$:

$$
K_p(a,b) = \sum_{m=1}^{M} \theta_{pm}\left[K^{\mathrm{RNA}}_m(a,b) + K^{\mathrm{GAT}}_m(a,b)\right] + w_{750}\,K_{\mathrm{top750}}(a,b) + w_{nb}\,e^{\gamma c_p}\,K_{\mathrm{nb}(p)}(a,b)
$$

| Term | Definition |
|---|---|
| $K^{\mathrm{RNA}}_m(a,b) = \sum_{g\in m} u_{ag}\,u_{bg}$ | Linear kernel on all genes of Leiden module $m$. $u_{cg} = z_{cg}\sqrt{\sigma_g}$: log1p z-score (Train, SD floor 0.1) weighted by the square root of the gene's SD, so variable genes count more |
| $K^{\mathrm{GAT}}_m(a,b) = \sum_{g\in m} v_{ag}\,v_{bg}$ | **Cell-specific GAT view.** Genes are split into 4 fixed groups; each group is masked in turn and re-predicted by the trained GAT from its neighbours, using that cell line's own attention. $v_{cg}$ is the re-predicted value, z-scored on Train and weighted like $u$ |
| $\theta_{pm}$ | Module attention (below) |
| $K_{\mathrm{top750}}$ | Linear kernel on the 750 highest-variance Train genes plus all cognate genes |
| $K_{\mathrm{nb}(p)}$ | Linear kernel on the protein's own gene and its 8 strongest GAT neighbours |
| $c_p$ | Train Spearman between protein $p$ and its own RNA, standardised over proteins. With γ = 1, proteins that track their RNA rely more on the neighbour kernel |

Module kernels are scaled so that their equal-weight sum has a mean Train diagonal of 1; the other kernels are scaled the same way.

### Module attention

$$
\theta_{pm} = M\cdot\mathrm{softmax}_m\left(\beta^{\top} f_{pm}\right), \qquad
f_{pm} = \Big[\log(1+\text{1-hop}_{pm}),\ \log(1+\text{2-hop}_{pm}),\ \mathbb{1}[\text{own}_{pm}],\ \log|m|\Big]
$$

1-hop and 2-hop are the GAT edge-score mass from the protein's gene (UniProt → gene, 1:1) into module $m$; own is 1 when the gene belongs to $m$. Features are standardised. **Only the 4 values of β are learned**, so every protein's module weighting comes from where its gene sits in the GAT network. 8,255 of 8,294 proteins have a cognate gene in the graph.

### Targets

Each protein's observed Train values are turned into rank-Gaussian scores, $y = \Phi^{-1}\big((\mathrm{rank} - 0.5)/n\big)$. Predictions are mapped back through $\Phi$ and the protein's Train quantiles. This limits the effect of outlying intensities.

### Training (644 Train cell lines only)

| Step | Method | Result |
|---|---|---|
| 1. β | Minimise tissue-grouped 4-fold CV error of kernel ridge inside Train, by gradient descent through the ridge solution (Adam lr 0.05, 60 steps, 60 proteins per step, per-protein α and neighbour weight learned jointly). 400 proteins with ≥ 95% Train observed | β = (1-hop −0.04, **2-hop +0.30**, own module −0.05, module size +0.18); CV loss 0.829 → 0.793 |
| 2. Shared settings | Grid $w_{750}\in\{0, 0.5, 1\}$, $w_{nb}\in\{0.5, 1, 2\}$, $\gamma\in\{0, 1\}$, α ∈ 6 log-spaced values 0.1–31.6; summed tissue-grouped 5-fold CV error on 300 proteins | $w_{750}$ = 1, $w_{nb}$ = 0.5, γ = 1, α = 3.16 |
| 3. Final fit | Kernel ridge per protein on its observed Train lines (missing lines get an infinite penalty) | 8,294 fitted proteins |

**Why tissue-grouped CV:** with leave-one-out, cell lines of the same tissue predict each other, regularisation is chosen near 0, and accuracy on new cell lines drops (pilot `notebook_tvt`: 0.654 → 0.632).

### Prediction for new cell lines

`predict_cell_line_proteins(expression, tissues)` takes raw `rsem_tpm` rows and tissue labels. The tissue is used only to centre the GAT input; unseen tissues use the Train mean. The function builds the RNA and GAT-view features, the kernels against the Train cell lines, sums the module parts, top-750 part and neighbour part, and maps the result back to the intensity scale.

### Interpretation

The prediction is an exact sum of parts:

$$
\hat{y}_p(c) = \sum_m \underbrace{\theta_{pm}\sum_{t\in\mathrm{Train}} \alpha_{pt}\left[K^{\mathrm{RNA}}_m + K^{\mathrm{GAT}}_m\right](c,t)}_{\text{module } m \text{ contribution}} + \text{top-750 part} + \text{neighbour part} + \text{offset}
$$

so each module's share of the prediction can be measured per protein and per cell line (used in the Biological-Finding branch).

### Results

<img src="figures/overview/gatention_validation.png" width="100%" alt="GATention validation" />

| Model | Validation mean ρ | Median ρ |
|---|---|---|
| Ridge on module scores (5-1) | 0.335 | – |
| Attention → MLP (10) | 0.356 | 0.374 |
| **GATention (10-2)** | **0.419** | **0.439** |

GATention is better than attention → MLP for 76% of the 7,760 scored proteins. The Validation set was used only once, for this table.

**Modules that drive the predictions** (mean share of prediction variance on Validation lines)

| Module | Genes | Share | Lead proteins | Program |
|---|---|---|---|---|
| M3 | 431 | 11.3% | GRHL2, BICDL2, KDF1, TMC4 | Epithelial |
| M2 | 640 | 5.5% | HSP90AA2P, RAB1C, GLUD2 | – |
| M4 | 410 | 5.3% | CPLX2, SYP, GDAP1L1 | Neuronal |
| M6 | 348 | 3.4% | LRRC32, HSPB7, ELN, SCUBE3 | Fibroblast / stroma |
| M7 | 338 | 2.9% | ABLIM3, RRAD, RND3 | – |
| M20 | 254 | 2.8% | BIRC5, KIF2C, EXO1 | Cell cycle |
| M9 | 284 | 2.8% | ANXA1, FHL2, AHNAK | – |
| M25 | 244 | 2.4% | APOL1, PSMB8, IFIT1 | Interferon, antigen processing |
| M18 | 254 | 2.1% | ANKS4B, HNF4A, EPS8L3 | Intestinal epithelium |
| M8 | 315 | 2.0% | TYROBP, RAB44, HK3 | Myeloid |
| M17 | 261 | 2.0% | KRT6C, DSG3, KRT6A | Squamous epithelium |
| M11 | 282 | 1.6% | MAGEC2, PAGE5, PAGE1 | Cancer–testis antigens |

With 8,294 proteins, many of them tissue-specific, lineage modules matter more here than in the 300-protein pilot benchmark, and attention also favours larger modules (β size +0.18).

---

## 11–13. Validation Metrics

Each observed (cell line, protein) value in Validation is paired with its prediction.

<p>
<img src="figures/gatention/validation_obs_vs_pred.png" width="38%" alt="Observed vs predicted" />
<img src="figures/gatention/validation_gene_rmse.png" width="60%" alt="Per cell line gene RMSE" />
</p>

| Model | Cell lines | Pairs | RMSE | Pooled Spearman ρ | Median per-line gene RMSE |
|---|---|---|---|---|---|
| Attention → MLP | 146 | 752,041 | 0.837 | 0.880 | 0.588 |
| **GATention** | 146 | 752,041 | **0.798** | **0.891** | **0.543** |

The pooled Spearman is high because it also ranks proteins against each other (baseline abundance differences); the per-protein ρ (0.419) is the stricter metric. Test cell lines have not been used yet.

---

## Progress Log

| Stage | Validation mean ρ |
|---|---|
| Original notebook (GATv1, 54 modules, MLP 2 × 128) | 0.296 |
| Gated GATv2 + new Leiden rule | 0.309–0.312 |
| Tuned attention → MLP (log1p scores, head outputs + scores, 1 × 512 MLP, ensemble) | 0.357 |
| **GATention** | **0.419** |

The first two values used Validation for epoch selection and are slightly optimistic; re-measured fairly (Train-CV epochs, 5-seed ensemble), the original setup gives 0.318.

## Files in This Branch

| File | Description |
|---|---|
| `trans2prot_eda.ipynb` | Full notebook with outputs |
| `gat_grn_model.pt` | Trained gated GATv2 weights and preprocessing statistics (used by the other branches) |
| `gat_grn_edges.tsv` | Network edges: `gene_id_a`, `gene_id_b`, `edge_score`, `candidate_pearson_r` |
| `gat_grn_modules.tsv` | `gene_id`, `label`, `module`, `module_size` |
| `gat_grn_resolution.tsv` | Resolution sweep: stability, coherence, largest module, modularity, status |
| `gat_grn_resolution_validation.tsv` | 5-1 validation: ridge protein ρ, random-module ρ, bootstrap intervals |
| `original_gat_grn_modules_20261126.tsv` | Modules of the earlier GATv1 pipeline, kept for comparison |
| `notebook_tvt_protein_split.tsv` | Proteomics Train / Validation / Test cell lines |
| `*_cell_line_heatmap.{rows,columns,entropy}.tsv` | Heatmap row/column IDs and per-line Shannon entropy |

## Notes

- Raw data are read from `../data/raw` (or `data/raw`) and `../data/reference/gencode_v49_gene_biotypes.tsv`.
- GPU training makes the GAT graph differ slightly between runs; the module count moves by a few (336 in the saved run) and ρ by about ±0.003.
- Edge scores describe contribution to expression reconstruction, not regulatory direction or causality.
