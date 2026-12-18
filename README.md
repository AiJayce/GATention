# trans2prot: GATention

**GATention** predicts protein abundance from bulk RNA-seq of cancer cell lines. It learns a gene–gene network with a gated graph attention network (GATv2), splits the network into Leiden modules, and predicts each protein with a kernel ridge regression whose kernel is an attention-weighted sum of module kernels.

> **Which version should I use?**
> - **Single-cell RNA (scRNA-seq / CITE-seq):** use [**scGATention**](https://github.com/AiJayce/GATention/tree/scGATention), the single-cell version that predicts surface protein. Its method, benchmark and notebooks are on that branch.
> - **Bulk RNA-seq:** you are in the right place. Read on below.

## Pipeline

```mermaid
flowchart TD
    subgraph N1["01 · trans2prot_eda.ipynb"]
        direction TB
        A["Bulk RNA-seq: 1,566 cell lines<br/>36,359 genes, log1p TPM"] --> C["Candidate graph<br/>top-16 correlated genes"]
        C --> D["Gated GATv2<br/>rebuilds masked genes"]
        D --> E["Gene network, 4 best neighbours<br/>→ 336 Leiden modules"]
        D --> G["GAT view: genes re-predicted<br/>for each cell line"]
        E --> H["Module kernels × module attention θ<br/>+ top-750 and neighbour kernels"]
        G --> H
        H --> I["Kernel ridge per protein<br/>trained on 644 cell lines"]
        I --> J["Abundance of 8,294 proteins"]
    end
    K[("saved gene network")]
    subgraph N2["02 · trans2prot_benchmark_pilot.ipynb"]
        L["Refit on 300 proteins<br/>vs 8 T2Pdecoder models"] --> M["3 splits + 8 extra<br/>held-out-tissue splits"]
    end
    subgraph N3["03 · reason_finding.ipynb"]
        Q["Refit on the same 300 proteins<br/>5 tissue-grouped folds"] --> R["Trace errors to module,<br/>gene and GAT neighbour"]
    end
    N1 --> K
    K --> L
    K --> Q
```

Notebook 01 learns the gene network from RNA alone and trains the protein predictor. Notebooks 02 and 03 reuse the saved network (`gat_grn_model.pt`, `gat_grn_edges.tsv`, `gat_grn_modules.tsv`) and refit the kernel regression on their own training cell lines.

### GATention Architecture

The diagram above shows the cell-line version in this repository. The figure below shows the full pipeline of the later version for CPTAC patient samples. The core is the same: a gated GATv2 network, Leiden modules, module attention kernels and one kernel ridge per protein. It adds a second gene network, biological annotations and a correction for each cancer type.

<img src="figures/overview/gatention_transductive_pipeline.png" width="100%" alt="GATention pipeline on CPTAC in six steps: data selection and preprocessing, two gene networks, Leiden modules, module attention kernel, kernel ridge and ensemble, cancer-type fine-tuning">

*GATention on CPTAC. Blue: RNA. Orange: protein. Purple nodes in the networks of step 2: non-coding RNA.*

1. **Data selection and preprocessing.** 1,351 samples (1,023 tumour, 328 normal) from 10 cancer types, with RNA and protein normalized within each cohort. Missing protein values stay missing. Models are trained on Train samples only.
2. **Two gene networks.** Each network starts from the 16 most correlated RNAs per gene and learns by rebuilding masked RNA. Network A uses 7,782 coding RNAs. Network B (BioGAT) uses 30,173 coding and non-coding RNAs, and its attention also sees 14 node annotations and 7 edge types. The 4 best edges per gene are kept.
3. **Leiden modules.** Each network is split into gene modules. The resolution is chosen by stability and cohesion.
4. **Module attention kernel.** Each module gives an RNA kernel and a GAT attention kernel. The weight θ of a module for protein *p* depends on 8 features: 4 from the network and 4 from biology (non-coding RNA, translation, RNA-binding proteins and CORUM complex partners). Kernels for the most variable genes and for network neighbours and complex partners are added.
5. **Kernel ridge and ensemble.** Each protein is fitted on its observed Train values, once with network A and once with network B. The two predictions are averaged.
6. **Cancer-type fine-tuning.** If the cancer type of a sample is in Train, a second kernel ridge on the residuals of that cancer type corrects the prediction. For an unseen cancer type, the pan-cancer prediction is used as is.

The notebooks, equations and results in this README are for the cell-line version, which has one network and no cancer-type fine-tuning. The code and data of the CPTAC version are not included here.

## Algorithm

GATention works in two stages. Steps 1–4 learn a gene network from RNA alone; steps 5–7 use that network to predict each protein. Numbers come from the saved run of [`trans2prot_eda.ipynb`](trans2prot_eda.ipynb).

### 1. RNA input and candidate graph

Every gene that is observed and variable in the Train cell lines is kept: **36,359 genes**, including lncRNAs and pseudogenes, with no expression filter. Each gene is centred on its Train mean within the tissue $`t(c)`$ of cell line $`c`$, then scaled and clipped. Centring stops tissue identity from creating gene–gene correlation:

```math
x_{cg}=\log(1+\mathrm{TPM}_{cg}),\qquad
\tilde x_{cg}=\mathrm{clip}\!\left(\frac{x_{cg}-\mu_{t(c),g}}{\max(\sigma_g,\,0.1)},\,-10,\,10\right)
```

Each gene is linked to its 16 most positively correlated genes, giving 499,483 candidate edges. The GAT can only choose among these.

### 2. Gated GATv2 network learning

In each Train cell line, 25% of the genes are masked and rebuilt from their neighbours. For target gene $`i`$, neighbour $`j`$ and head $`k`$ (4 heads × 8 channels), let $`h_j`$ be the mask flag and $`e_i`$ a learned 16-dimensional gene embedding:

```math
f_j=\big[\tilde x_j(1-h_j)\,\Vert\,h_j\,\Vert\,e_j\big],\qquad
s^{(k)}_{ij}=a_k^{\top}\,\mathrm{LeakyReLU}_{0.2}\!\left(W^{(k)}_{src}f_j+W^{(k)}_{tgt}e_i\right)
```

```math
\alpha^{(k)}_{ij}=\frac{g_{ij}\,(1-h_j)\,\exp s^{(k)}_{ij}}{\exp\!\big(w_k^{\top}e_i+c_k\big)+\sum_{l\in N(i)}g_{il}\,(1-h_l)\,\exp s^{(k)}_{il}},\qquad g_{ij}=\mathrm{sigmoid}(\phi_{ij})
```

```math
\hat x_i=\mathrm{MLP}\Big(\Big[\big\Vert_{k=1}^{4}\sum_{j\in N(i)}\alpha^{(k)}_{ij}V^{(k)}f_j\ \Big\Vert\ e_i\Big]\Big)
```

- **Attention** $`\alpha_{ij}`$ depends on the neighbour's current value, so the same neighbour can get a different weight in each cell line.
- **Gate** $`g_{ij}`$ is a learned on/off switch for each edge, shared by all cell lines.
- **Sink** (first term of the denominator) lets a gene use no neighbour, so closing one edge does not force weight onto the others.

The loss is the error on the masked values $`M`$ plus a penalty that closes unhelpful gates:

```math
\mathcal L=\frac{1}{|M|}\sum_{(c,i)\in M}\big(\hat x_{ci}-\tilde x_{ci}\big)^2+0.02\,\bar g
```

On Validation cell lines the masked error is **0.453**, against 0.502 for a correlation-weighted average of the same neighbours and 0.785 for the gene mean.

### 3. Edge selection and Leiden modules

Each edge is scored by its learned gate times its Train correlation, and each gene keeps its 4 best neighbours:

```math
S_{ij}=g_{ij}\,r_{ij}
```

This leaves **119,415 edges**, which Leiden clustering splits into gene modules. The resolution is chosen from 17 values in three steps:

1. Drop resolutions whose largest module holds more than 10% of the genes.
2. Drop those with less than 90% of the best stability (agreement between clusterings after removing 10% of edges or changing the seed).
3. Take the one with the highest coherence gain: the within-module correlation in Validation RNA, minus that of random modules of the same sizes.

The result is **336 modules** (resolution 10, 3–675 genes each). The edge score measures how much a neighbour helps reconstruction, not regulatory direction or causality.

### 4. Cell-specific GAT view

The trained GAT re-predicts every gene of every cell line from its neighbours, hiding one of four gene groups at a time. Because attention depends on the cell line's own values, this gives a second, network-smoothed transcriptome for each cell line.

### 5. Kernel for each protein

The similarity of cell lines $`a`$ and $`b`$ for protein $`p`$ is a sum of three parts:

```math
K_p(a,b)=\underbrace{\sum_{m=1}^{M}\theta_{pm}\big[K^{RNA}_m+K^{GAT}_m\big]}_{\text{gene modules}}
+\underbrace{w_{750}\,K_{750}}_{\text{variable genes}}
+\underbrace{w_{nb}\,e^{\gamma c_p}\,K_{nb(p)}}_{\text{own gene and neighbours}}
```

```math
K^{RNA}_m(a,b)=\sum_{g\in m}u_{ag}u_{bg},\quad u_{cg}=z_{cg}\sqrt{\sigma_g},\qquad
K^{GAT}_m(a,b)=\sum_{g\in m}v_{ag}v_{bg}
```

| Term | Meaning |
|---|---|
| $`K^{RNA}_m`$ | Similarity over the genes of module $`m`$. $`z`$ is the Train z-score of log1p TPM (SD floor 0.1); $`\sqrt{\sigma_g}`$ gives variable genes more weight |
| $`K^{GAT}_m`$ | The same on the GAT view, where $`v`$ is the z-scored view with the same weight |
| $`K_{750}`$ | The 750 most variable genes plus all cognate genes (the genes that encode the proteins) |
| $`K_{nb(p)}`$ | The protein's cognate gene and its 8 strongest GAT neighbours |
| $`c_p`$ | Train Spearman between the protein and its own RNA, standardised over proteins. With $`\gamma=1`$, proteins that follow their RNA lean more on $`K_{nb(p)}`$ |

Each part is scaled to a mean Train diagonal of 1.

### 6. Module attention

The weight of each module for each protein comes from where the protein's gene sits in the network:

```math
\theta_{pm}=M\cdot\frac{\exp(\beta^{\top}\psi_{pm})}{\sum_{m'=1}^{M}\exp(\beta^{\top}\psi_{pm'})},\qquad
\psi_{pm}=\big[\log(1+H^{(1)}_{pm}),\ \log(1+H^{(2)}_{pm}),\ o_{pm},\ \log|m|\big]
```

$`H^{(1)}`$ and $`H^{(2)}`$ are the 1-hop and 2-hop edge-score mass from the protein's gene into module $`m`$, $`o_{pm}`$ is 1 if the module contains that gene, and $`|m|`$ is the module size. The features are standardised. **Only the 4 values of $`\beta`$ are learned**, shared by all proteins, which keeps the model stable with a few hundred cell lines.

### 7. Rank-Gaussian kernel ridge regression

The observed Train values of each protein are turned into rank-Gaussian scores, which limits the pull of outliers. The regression then has a closed form:

```math
y_{cp}=\Phi^{-1}\!\left(\frac{\mathrm{rank}(Y_{cp})-0.5}{n_p}\right),\qquad
\hat\alpha_p=(K_p+\lambda I)^{-1}(y_p-\bar y_p),\qquad
\hat y_p(c)=\bar y_p+\sum_{a\in Train}K_p(c,a)\,\hat\alpha_{pa}
```

Here $`n_p`$ is the number of Train cell lines in which the protein was measured; the others are left out of its fit. The prediction is mapped back to protein intensity through the protein's Train quantile function $`Q_p`$:

```math
\hat Y_{cp}=Q_p\big(\Phi(\hat y_p(c))\big)
```

**Why the prediction can be explained.** The kernel is a sum, so the score before the quantile step is exactly a sum of module contributions. This is what notebook 03 uses to trace errors back to modules and genes:

```math
\hat y_p(c)=\sum_{m}\underbrace{\theta_{pm}\sum_{a\in Train}\hat\alpha_{pa}\big[K^{RNA}_m+K^{GAT}_m\big](c,a)}_{\text{contribution of module }m}+\text{top-750 part}+\text{neighbour part}+\bar y_p
```

**How settings are chosen**

| Setting | Chosen by | Selected |
|---|---|---|
| GAT checkpoint, Leiden resolution | Validation **RNA** only; no protein values | Step 2,500; resolution 10 |
| $`\beta`$ | Gradient descent through the ridge solution, 4-fold CV on 400 Train proteins | 1-hop −0.04, 2-hop +0.30, own module −0.05, size +0.18 |
| $`w_{750}`$, $`w_{nb}`$, $`\gamma`$, $`\lambda`$ | Grid search, 5-fold CV on 300 of those proteins | 1, 0.5, 1, 3.16 |

Both cross-validations use only Train cell lines and keep each tissue in a single fold. With leave-one-out, cell lines of the same tissue would predict each other and the regularisation would be set too weak.

## Key Novelty

- **Network-defined Feature Groups:** Gene modules come from a network that the GAT learns while reconstructing expression. They are not taken from fixed pathway databases.
- **Non-coding Genes as Network Context:** lncRNAs and pseudogenes stay in the graph on purpose. Ribosomal pseudogene modules later turn out to carry signal for ribosomal proteins.
- **Interpretable Additive Prediction:** The prediction splits exactly into per-module contributions. Errors can be traced back from protein → module → gene → GAT neighbour for each cell line.
- **Robust Transfer to Unseen Tissues:** Module-level expression patterns are more conserved across tissues than single-gene RNA. GATention keeps its accuracy when whole tissues are held out.

## Model Strengths

<img src="figures/overview/gat_network.png" width="720" alt="GAT-weighted gene network with Leiden modules" />

- **Learned Gene Network:** The GAT network reconstructs held-out expression better than a correlation top-4 network built from the same candidates, and its edges also co-vary at the protein level, which the graph never saw.

<img src="figures/overview/gatention_validation.png" width="100%" alt="GATention validation performance" />

- **Prediction Accuracy:** On the Sanger proteomics data (8,294 proteins, 146 validation cell lines), GATention raises the mean per-protein Spearman ρ from 0.356 (attention → MLP) to **0.419**. Pooled Spearman across all validation pairs is 0.891.

- **Benchmark Performance:** Against T2Pdecoder (paper) and the seven T2Pdecoder mechanism-study models (M0–M6), GATention ranks first on all three splits (median ρ 0.676 / 0.607 / 0.644) and wins all 8 extra held-out-tissue splits (mean 0.585, SD 0.014). See [Benchmark](#benchmark) for figures and full tables.

<img src="figures/overview/reason_own_module.png" width="100%" alt="Failure proteins concentrated in the ribosome module" />

- **Biological Interpretation:** The hardest proteins to predict are concentrated in the ribosome module (module 120). Their residuals move together, which points to a protein-level shared factor (complex stoichiometry) that RNA alone does not carry.

## Benchmark

GATention is compared with eight T2Pdecoder-family models on the same cell lines, proteins, splits and scoring. Every model is fitted on each split's Train cell lines. Full run: [`trans2prot_benchmark_pilot.ipynb`](trans2prot_benchmark_pilot.ipynb); more detail: [Benchmark branch](../../tree/Benchmark).

### Data and splits

The panel has 923 cell lines from 28 tissues, 36,366 genes and 300 proteins. These proteins have no missing values and high variance, and each has its own RNA, so every model can run.

| Split | Train / Test lines | Held out |
|---|---:|---|
| `random` | 738 / 185 | Random 20% of cell lines |
| `leave_tissue_out` | 662 / 261 | 6 whole tissues |
| `notebook_tvt` | 644 / 133 | Test lines of notebook 01 |
| 8 extra tissue splits | 119–370 test lines | Other random sets of whole tissues |

The main score is Spearman ρ across test cell lines, computed per protein and summarised by the median. MSE is pooled over all values, in protein z-score² units.

### Comparison models

| Model | What it is |
|---|---|
| T2Pdecoder (paper) | [Published recipe](https://github.com/Lucienxy/T2Pdecoder): contrastive RNA and protein encoders, then a protein VAE decoder. Retrained on each split |
| M0 T2Pdecoder | Released tumour-trained encoders, frozen; only the decoder is fitted |
| M1 control | M0 corrected with the protein's own RNA, by ridge regression |
| M2-H1 | M1 + RNA × translation-efficiency priors (TEDD) |
| M3-H3 | M1 + ribosome, initiation and elongation scores |
| M4-H6 | M1 + RNA-binding-protein score (POSTAR3) |
| M5-ALL | M1 + all of the above, 15 features |
| M6-MLP | M3 features in a small neural network per protein |

### Results on three splits

<img src="figures/benchmark_model_comparison.png" width="100%" alt="Median Spearman, MSE and per-protein Spearman distribution of nine models on three splits" />

*(a) Median per-protein ρ, (b) pooled MSE, (c) distribution of ρ over the 300 proteins.*

| Model | ρ random | ρ tissue-out | ρ tvt | ρ mean | MSE random | MSE tissue-out | MSE tvt |
|---|---:|---:|---:|---:|---:|---:|---:|
| **GATention** | **0.676** | **0.607** | **0.644** | **0.643** | **0.523** | **0.682** | **0.529** |
| M5-ALL | 0.486 | 0.459 | 0.483 | 0.476 | 0.692 | 0.874 | 0.669 |
| M6-MLP | 0.474 | 0.440 | 0.487 | 0.467 | 0.700 | 0.899 | 0.670 |
| M3-H3 | 0.465 | 0.431 | 0.489 | 0.462 | 0.706 | 0.907 | 0.675 |
| T2Pdecoder (paper) | 0.520 | 0.287 | 0.505 | 0.438 | 0.764 | 1.085 | 0.748 |
| M4-H6 | 0.444 | 0.421 | 0.417 | 0.428 | 0.733 | 0.919 | 0.719 |
| M1 control | 0.386 | 0.386 | 0.394 | 0.389 | 0.768 | 0.977 | 0.745 |
| M2-H1 | 0.386 | 0.386 | 0.393 | 0.389 | 0.768 | 0.977 | 0.745 |
| M0 T2Pdecoder | 0.203 | 0.234 | 0.185 | 0.207 | 1.139 | 1.066 | 1.112 |

GATention ranks first on both scores in every split. T2Pdecoder (paper) has the next best ρ when test tissues are also in Train, but falls to 0.287 when whole tissues are held out. M0 scores lowest; its encoders were trained on tumours, and only 280 of their 5,738 protein inputs exist in this panel.

### Protein-by-protein comparison

M5-ALL is the strongest comparison model on average. Each dot below is one protein; dots above the diagonal favour GATention.

<img src="figures/benchmark_paired_vs_best_other.png" width="100%" alt="Per-protein Spearman of GATention against M5-ALL" />

Median gain in ρ, with the share of proteins where GATention is better:

| Split | vs T2Pdecoder (paper) | vs M0 | vs M5-ALL |
|---|---:|---:|---:|
| `random` | +0.131 (99.7%) | +0.468 (100.0%) | +0.172 (99.7%) |
| `leave_tissue_out` | +0.289 (98.3%) | +0.335 (99.3%) | +0.126 (95.0%) |
| `notebook_tvt` | +0.118 (97.0%) | +0.456 (100.0%) | +0.140 (99.0%) |

### Observed and predicted values

<img src="figures/benchmark_observed_vs_predicted.png" width="100%" alt="Observed against predicted protein z-scores for T2Pdecoder, M5-ALL and GATention" />

*`random` split. GATention has the lowest RMSE (0.723, against 0.832 for M5-ALL and 0.874 for T2Pdecoder) and the highest pooled R² (0.448, against 0.269 and 0.193). All three models still pull extreme values towards the mean.*

### Eight more held-out-tissue splits

A single tissue split depends on which tissues are left out, so all nine models were run on eight more.

<img src="figures/benchmark_tissue_seeds.png" width="100%" alt="Nine models on eight extra held-out-tissue splits" />

| Model | Mean ρ | SD | Lowest | Highest | GATention wins | Mean MSE |
|---|---:|---:|---:|---:|---:|---:|
| **GATention** | **0.585** | **0.014** | **0.561** | **0.607** | n/a | **0.694** |
| M5-ALL | 0.415 | 0.062 | 0.272 | 0.470 | 8 of 8 | 1.643 |
| M4-H6 | 0.409 | 0.064 | 0.257 | 0.458 | 8 of 8 | 0.897 |
| M3-H3 | 0.399 | 0.049 | 0.292 | 0.454 | 8 of 8 | 1.771 |
| M6-MLP | 0.398 | 0.047 | 0.303 | 0.446 | 8 of 8 | 2.014 |
| T2Pdecoder (paper) | 0.393 | 0.047 | 0.293 | 0.437 | 8 of 8 | 0.941 |
| M1 control | 0.385 | 0.050 | 0.269 | 0.423 | 8 of 8 | 0.927 |
| M2-H1 | 0.382 | 0.058 | 0.246 | 0.425 | 8 of 8 | 0.929 |
| M0 T2Pdecoder | 0.187 | 0.078 | 0.013 | 0.244 | 8 of 8 | 1.230 |

GATention wins every split against every model, and its score varies 3–5 times less between splits.

### Which modules drive the predictions

<img src="figures/benchmark_module_attribution.png" width="100%" alt="Learned attention weights and the modules with the largest share of prediction variance" />

*(a) Learned attention weights β, (b) the modules with the largest share of prediction variance, (c) accuracy against how many modules a protein uses.*

- On all three splits, attention favours modules reached through **2-hop** network paths, and smaller modules.
- The largest contributors include a ribosomal module (120: RPS3, RPL7, RACK1) and one with mitochondrial proteins (19: MRPL4, COX5B). No module exceeds 4.6%.
- These shares leave out the top-750 and neighbour kernels, which carry most of the prediction. In notebook 03, the modules account for a median 14% of its variance.

## Workflow

| Step | Process | Notebook | Description |
|:---:|---|---|---|
| **01** | [**GATention Model**](../../tree/GATention-Model) | [`trans2prot_eda.ipynb`](trans2prot_eda.ipynb) | Data profiling (Sanger RNA-seq, proteomics, DepMap 23Q4), gated GATv2 network learning and validation, Leiden module selection, module attention, and the final GATention predictor on 8,294 proteins. |
| **02** | [**Benchmark**](../../tree/Benchmark) | [`trans2prot_benchmark_pilot.ipynb`](trans2prot_benchmark_pilot.ipynb) | Comparison with T2Pdecoder (paper) and the T2Pdecoder mechanism-study models M0–M6 on the same data, splits and metrics, including 8 extra held-out-tissue splits. |
| **03** | [**Biological Finding**](../../tree/Biological-Finding) | [`reason_finding.ipynb`](reason_finding.ipynb) | Which network modules help or hurt protein prediction, why some proteins fail, and reverse attention tracing of errors from protein to module, gene and GAT neighbour. |

The step links open the branch with the detailed explanation of each step. The notebook links open the notebook (with all outputs) directly from `main`.

## Repository Layout

`main` holds all three notebooks with their results and figures. Each step branch holds the same files for its own step, plus a detailed README.

| File | Step | Description |
|---|---|---|
| [`trans2prot_eda.ipynb`](trans2prot_eda.ipynb) | 01 | EDA, GAT network, Leiden modules, GATention |
| [`trans2prot_benchmark_pilot.ipynb`](trans2prot_benchmark_pilot.ipynb) | 02 | Benchmark against T2Pdecoder and M0–M6 |
| [`reason_finding.ipynb`](reason_finding.ipynb) | 03 | Module-level analysis of prediction failures |
| `gat_grn_model.pt` | 01 → 02, 03 | Trained gated GATv2 weights and preprocessing statistics |
| `gat_grn_edges.tsv` | 01 → 02, 03 | GAT network edges (119,415) with edge scores |
| `gat_grn_modules.tsv` | 01 → 02, 03 | Leiden module assignment of the 36,359 graph genes |
| `notebook_tvt_protein_split.tsv` | 01 → 02, 03 | Fixed Train / Validation / Test cell-line split of the proteomics data |
| `gat_grn_resolution*.tsv`, `original_gat_grn_modules_20261126.tsv`, `*_cell_line_heatmap.*.tsv` | 01 | Resolution sweep and validation, earlier modules, heatmap IDs |
| `benchmark_pilot_*.tsv` | 02 | Benchmark metrics, overall and per protein |
| `reason_finding_*.tsv` | 03 | Protein, module, cell-line, linear-effect and Enrichr tables |
| `figures/` | all | Figures used in the READMEs |
| `requirements.txt` | all | Python packages used |

## Data

| Source | File | Use |
|---|---|---|
| Sanger Cell Model Passports | `rnaseq_all_20260323.csv.gz` | RNA-seq (rsem_tpm), 1,566 cell lines × 41,145 genes |
| Sanger Cell Model Passports | `Proteomics_20250211.zip` | Protein intensity, 948 cell lines × 8,453 proteins |
| Sanger Cell Model Passports | `model_list_latest.csv.gz`, `gene_identifiers_latest.csv.gz` | Cell-line and gene metadata |
| DepMap 23Q4 | `OmicsExpressionProteinCodingGenesTPMLogp1_23Q4.csv` | Comparison expression matrix (EDA) |
| GENCODE v49 | `gencode_v49_gene_biotypes.tsv` | Gene biotype annotation |

Raw data are not included in this repository. Place them under `data/raw/` and `data/reference/` next to the code folder.

## Discussion

### 1. Potential Applications
- Estimates protein abundance for cell lines or samples that have RNA-seq but no proteomics.
- Shows which gene modules drive each protein's prediction, which can guide hypotheses about post-transcriptional regulation.
- Flags samples whose RNA profile is broken (for example MZ1-PC) through unusually large prediction errors.

### 2. Methodological Advantages
- Combines a learned gene network, module-level kernels and a small attention model (4 parameters), so it stays stable with a few hundred training cell lines.
- Selects all kernel-regression settings with tissue-grouped cross-validation, which avoids the optimistic tuning that leave-one-out gives when cell lines of the same tissue predict each other.
- Gives an exact additive decomposition of each prediction, not a post-hoc approximation.

### 3. Limitations
- The GAT graph was trained once on RNA from the main notebook's Train cell lines. No protein values were used, but some test cell lines of other splits may have contributed RNA to the graph structure.
- The benchmark uses a 300-protein pilot panel of highly expressed, mostly housekeeping proteins.
- "Helps" or "hurts" in the biological analysis refers to prediction, not to evidence of translational regulation.

### 4. Future Directions
- Predict protein complexes (such as the ribosome) jointly, as a shared complex factor plus protein-specific deviations.
- Let module attention depend on cell-line lineage, so lineage marker modules do not mislead predictions in other lineages.
- Add RNA quality control before training, and validate on tumour proteomics (CPTAC).
