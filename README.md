# scGATention: GATention for single-cell surface protein

**scGATention** predicts surface-protein (ADT) abundance from RNA in CITE-seq data. It carries [GATention](https://github.com/AiJayce/GATention/tree/main) from bulk cancer cell lines to single cells: cells are pooled into metacells, two gated graph attention networks (GATv2) are learned over the transcriptome, Leiden splits them into gene modules, and each antibody is predicted by a kernel ridge regression whose kernel is an attention-weighted sum of module kernels.

On Hao 2021 PBMC CITE-seq (224 antibodies, 8 donors) it has the highest median per-protein Spearman ρ of all 14 models on all three splits, in all 8 donor seeds against the strongest rivals. Its one clear loss is to the cell-type × donor oracle on unseen cell types.

**Contents:** [Pipeline](#pipeline) · [Notebooks](#notebooks) · [Method](#method) · [Benchmark](#benchmark) · [Run it](#run-it) · [Data](#data) · [Files](#files) · [Discussion](#discussion)

## Pipeline

```mermaid
flowchart TD
    subgraph N1["01 · scGATention.ipynb"]
        A["CITE-seq: 161,159 cells × 20,729 genes, 224 antibodies"] --> C["2,125 metacells, ADT as CLR and DSB<br/>split into Train and Test in 3 ways"]
        C --> E["Network A: gated GATv2<br/>protein-coding RNA"]
        C --> F["Network B: BioGAT<br/>all RNA, 7 edge types, 14 node facts"]
        E --> G["Leiden modules + metacell-specific GAT view"]
        F --> G
        G --> H["Module kernels × module attention θ"]
        H --> I["Kernel ridge per antibody + cell-type fine-tuning"]
        I --> J["Average A and B, map back to ADT units"]
    end
    K[("prediction cache")]
    subgraph N2["02 · scGATention_benchmark.ipynb"]
        L["13 comparison models + oracle ceiling"] --> M["Spearman, MSE, paired comparison"]
        M --> N["8 donor seeds, decision rule"]
    end
    J --> K
    K --> L
```

The two notebooks meet only at the cache. The benchmark never opens the raw data, so it can be rerun without refitting scGATention.

## Notebooks

| Step | Notebook | What it does | Open |
|:---:|---|---|---|
| **01** | `scGATention.ipynb` | Data → metacells → networks → predictions | [GitHub](code/scGATention.ipynb) · [nbviewer](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb) |
| **02** | `scGATention_benchmark.ipynb` | Comparison models, figures, 8-seed decision | [GitHub](code/scGATention_benchmark.ipynb) · [nbviewer](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb) |

Both are stored with their outputs; the notebook text is in Korean. If GitHub is slow to render them, use nbviewer. These links open the matching nbviewer section directly:

| README section | Notebook section |
|---|---|
| [1. ADT targets](#1-adt-targets-clr-and-dsb) | [01 §2 panel](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#2.-%ED%8C%A8%EB%84%90%EA%B3%BC-cognate-%EC%9C%A0%EC%A0%84%EC%9E%90) · [01 §3 CLR and DSB](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#3.-ADT-%ED%83%80%EA%B9%83-%EB%91%90-%EC%A2%85%EB%A5%98:-CLR%EA%B3%BC-DSB) |
| [2. Metacells](#2-metacells) | [01 §4 construction](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#4.-Metacell-%EA%B5%AC%EC%84%B1) · [01 §5 aggregation curve](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#5.-%EC%A7%91%EA%B3%84-%EC%9E%85%EB%8F%84-%EA%B3%A1%EC%84%A0-%E2%80%94-%EB%AC%B6%EC%9D%84%EC%88%98%EB%A1%9D-%EC%8B%A0%ED%98%B8%EA%B0%80-%EC%82%B4%EC%95%84%EB%82%98%EB%8A%94%EA%B0%80) |
| [3. Splits](#3-splits) | [01 §6 splits](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#6.-%EB%B6%84%ED%95%A0) |
| [4. Gene networks](#4-gene-networks-gated-gatv2) | [01 §7 networks A and B](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#7.-GATention-1%EB%8B%A8%EA%B3%84:-%EB%84%A4%ED%8A%B8%EC%9B%8C%ED%81%AC-(A)%EC%99%80-(B)) |
| [5. Module kernel regression](#5-module-kernel-regression) | [01 §8 kernel ridge](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#8.-GATention-2%EB%8B%A8%EA%B3%84:-%EB%AA%A8%EB%93%88-%EC%BB%A4%EB%84%90-ridge) |
| [Comparison models](#comparison-models) | [02 §1 baselines and oracle](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#1.-%EB%B9%84%EA%B5%90-%EB%AA%A8%EB%8D%B8%EA%B3%BC-%EC%B2%9C%EC%9E%A5) · [02 §3 T2Pdecoder family](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#3.-T2Pdecoder-%EA%B3%84%EC%97%B4-(%EB%85%BC%EB%AC%B8-+-%EA%B8%B0%EC%A0%84-%EC%97%B0%EA%B5%AC-M0%E2%80%93M6)) |
| [Results](#results) | [02 §4 comparison](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#4.-%EB%B9%84%EA%B5%90-%ED%91%9C%EC%99%80-%EA%B7%B8%EB%A6%BC) · [02 §5 paired](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#5.-%EA%B0%80%EC%9E%A5-%EA%B0%95%ED%95%9C-%EB%B9%84%EA%B5%90-%EB%AA%A8%EB%8D%B8%EA%B3%BC-%EB%8B%A8%EB%B0%B1%EC%A7%88%EB%B3%84-%EB%B9%84%EA%B5%90) · [02 §6 observed vs predicted](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#6.-%EC%8B%A4%EC%B8%A1%EA%B3%BC-%EC%98%88%EC%B8%A1) |
| [Eight donor seeds](#eight-donor-seeds) | [02 §7 seeds and decision](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#7.-%EA%B3%B5%EC%97%AC%EC%9E%90-%EC%8B%9C%EB%93%9C-%EB%B0%98%EB%B3%B5%EA%B3%BC-%ED%8C%90%EC%A0%95) |
| [Ablation](#ablation-one-network-per-cell-type) | [01 §9 experiment](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention.ipynb#9.-%EC%B6%94%EA%B0%80-%EC%8B%A4%ED%97%98:-%EC%84%B8%ED%8F%AC%ED%83%80%EC%9E%85%EB%B3%84-%EB%84%A4%ED%8A%B8%EC%9B%8C%ED%81%AC) · [02 §5-1 scores](https://nbviewer.org/github/AiJayce/GATention/blob/scGATention/code/scGATention_benchmark.ipynb#5-1.-ablation:-%EC%84%B8%ED%8F%AC%ED%83%80%EC%9E%85%EB%B3%84-%EB%84%A4%ED%8A%B8%EC%9B%8C%ED%81%AC) |

## Method

Numbers in this section come from the headline seed (`20261215`).

### 1. ADT targets: CLR and DSB

Raw antibody counts mix the signal with sequencing depth and non-specific binding. Two normalisations are carried through every step, and a conclusion is trusted only if it holds on both.

**CLR** (centred log ratio) is the normalisation supplied with the dataset. It expresses each antibody relative to the cell's own average. The 224 values of a cell therefore have an almost fixed sum, which makes them easier to predict from one another.

**DSB** (denoised and scaled by background) measures how many background SDs a value lies above background. The public file has no empty droplets, so background is estimated from the negative cell population instead. For count $`n_{cp}`$ of antibody $`p`$ in cell $`c`$ from lane $`\ell`$, a two-component Gaussian mixture is fitted to the log counts, and the component with the lower mean is the background:

```math
L_{cp}=\log(1+n_{cp}),\qquad
L_{cp}\sim \pi_{\ell p}\,\mathcal N\!\left(\mu^{bg}_{\ell p},(\sigma^{bg}_{\ell p})^2\right)+(1-\pi_{\ell p})\,\mathcal N\!\left(\mu^{fg}_{\ell p},(\sigma^{fg}_{\ell p})^2\right),\qquad
Z_{cp}=\frac{L_{cp}-\mu^{bg}_{\ell p}}{\sigma^{bg}_{\ell p}}
```

The per-cell technical component $`t_c`$ is the first principal component of the four isotype controls and the cell's mean background value. It is regressed out within each lane:

```math
\mathrm{DSB}_{cp}=Z_{cp}-\hat b_{\ell p}\,t_c
```

<img src="code/figures/sgb_adt_targets.png" width="100%" alt="CLR and DSB compared on marker separation, depth coupling, per-cell sum and background" />

CLR separates marker-positive cells more sharply (a), but panel (c) shows its near-constant per-cell sum. DSB removes that constraint.

### 2. Metacells

Single-cell RNA is too sparse for a gene–gene correlation graph, and a sample × sample kernel over 161,159 cells would take about 208 GB. Cells are therefore pooled in groups of up to $`k=100`$, **at random** within each (donor, lane, `celltype.l2`) stratum. Random grouping matters: kNN pooling would build the RNA structure used for prediction into the samples themselves.

For metacell $`s`$ with cell set $`C_s`$, RNA is averaged in count space and ADT on its own scale:

```math
X_{sg}=\log\!\Big(1+\frac{1}{|C_s|}\sum_{c\in C_s}\big(e^{x_{cg}}-1\big)\Big),\qquad
Y_{sp}=\frac{1}{|C_s|}\sum_{c\in C_s}y_{cp}
```

Groups below 10 cells are dropped. This leaves **2,125 metacells from 159,316 cells (98.9%)**.

<img src="code/figures/sgb_aggregation_curve.png" width="100%" alt="RNA-protein correlation against the number of cells per metacell" />

Pooling raises the median correlation between an antibody and its own (cognate) RNA from 0.10 to 0.30 on CLR and from 0.11 to 0.35 on DSB. After cell-type means are removed, the DSB correlation still rises from 0.04 to 0.10, so the gain is not only cell-type averaging. DSB peaks at $`k=100`$.

### 3. Splits

| Split | Held out | Question | Train / Test metacells |
|---|---|---|---:|
| `random_donor` | 20% of metacells, after setting 2 donors aside | Same donors and cell types | 1,266 / 317 |
| `leave_donor_out` | 2 whole donors | New person | 1,583 / 542 |
| `leave_celltype_out` | 6 whole `celltype.l2` types | New cell type | 1,706 / 419 |

Networks, modules, kernels and hyper-parameters are fitted on Train only, separately for each split.

### 4. Gene networks: gated GATv2

**Input.** Each gene is centred on its Train mean within `celltype.l1`, then scaled and clipped. The network thus learns how genes vary together inside a cell type, not which cell type a metacell is:

```math
\tilde x_{sg}=\mathrm{clip}\!\left(\frac{X_{sg}-\mu_{t(s),g}}{\max(\sigma_g,\,0.1)},\,-10,\,10\right)
```

**Two networks.** Both start from each gene's 16 most positively correlated genes.

| | Network A (coding) | Network B (BioGAT) |
|---|---|---|
| Genes | 15,343 protein-coding and cognate RNAs | All 20,729 RNAs |
| Candidate edges | Correlation | Correlation + 6 kinds of prior edge: RBP binding, pseudogene–parent, antisense–sense, CORUM complex, bidirectional promoter, neighbouring gene |
| Extra node input | None | 14 facts: RNA class (4), translation role (8), panel cognate, complex member |

**Attention.** The task is to rebuild a randomly masked 25% of genes from their neighbours. For target gene $`i`$, neighbour $`j`$ and head $`k`$ (4 heads × 8 channels), let $`h_j`$ be the mask flag, $`e_i`$ a learned 16-dimensional gene embedding and $`n_i=[e_i\,\Vert\,\mathrm{facts}_i]`$ (no facts in network A):

```math
f_j=\big[\tilde x_j(1-h_j)\,\Vert\,h_j\,\Vert\,n_j\big],\qquad
s^{(k)}_{ij}=a_k^{\top}\,\mathrm{LeakyReLU}_{0.2}\!\left(W^{(k)}_{src}f_j+W^{(k)}_{tgt}n_i\right)+q_k^{\top}r_{ij}
```

```math
\alpha^{(k)}_{ij}=\frac{g_{ij}\,(1-h_j)\,\exp s^{(k)}_{ij}}{\exp\!\big(w_k^{\top}n_i+c_k\big)+\sum_{l\in N(i)}g_{il}\,(1-h_l)\,\exp s^{(k)}_{il}},\qquad g_{ij}=\mathrm{sigmoid}(\phi_{ij})
```

```math
\hat x_i=\mathrm{MLP}\Big(\Big[\big\Vert_{k=1}^{4}\sum_{j\in N(i)}\alpha^{(k)}_{ij}V^{(k)}f_j\ \Big\Vert\ e_i\Big]\Big)
```

- **Gate** $`g_{ij}`$: a learned switch for each edge. A penalty pushes unhelpful edges towards zero.
- **Sink** (first term of the denominator): lets a gene use no neighbour, so closing one edge does not force weight onto the others.
- **Edge-type bias** $`q_k^{\top}r_{ij}`$: $`r_{ij}`$ marks which of the 7 edge types apply. Network B only.

**Training.** Masked error plus the gate penalty, with AdamW for 2,500 steps. The checkpoint is chosen on one Train donor kept out of the fit ($`M`$ is the set of masked values):

```math
\mathcal L=\frac{1}{|M|}\sum_{(s,i)\in M}\big(\hat x_{si}-\tilde x_{si}\big)^2+0.02\,\bar g
```

**Modules.** Each edge is scored as gate × Train correlation, $`g_{ij}\,|\rho_{ij}|`$, and each gene keeps its 4 best neighbours. Leiden then clusters the network. Among 17 resolutions, those with a module above 10% of genes are dropped, then those below 90% of the best stability; the highest coherence on the held-out Train donor wins.

| Split | Network | Genes | Edges | Modules | Masked MSE | Predicting the mean |
|---|---|---:|---:|---:|---:|---:|
| `random_donor` | A | 15,228 | 56,737 | 160 | 0.176 | 0.377 |
| | B | 20,444 | 75,803 | 75 | 0.137 | 0.293 |
| `leave_donor_out` | A | 15,228 | 56,620 | 201 | 0.175 | 0.372 |
| | B | 20,445 | 75,684 | 386 | 0.135 | 0.288 |
| `leave_celltype_out` | A | 15,330 | 57,047 | 112 | 0.182 | 0.400 |
| | B | 20,703 | 76,638 | 381 | 0.140 | 0.306 |

**GAT view.** The trained network re-predicts every gene of every metacell from its neighbours, hiding a quarter of the genes at a time. Because attention depends on the metacell's own values, this gives a second, network-smoothed transcriptome that differs from metacell to metacell.

### 5. Module kernel regression

Steps 5.1–5.4 run once per network; 5.5 combines the two.

**5.1 Kernel.** The similarity of metacells $`a`$ and $`b`$ for antibody $`p`$ is

```math
K_p(a,b)=\underbrace{\sum_{m=1}^{M}\theta_{pm}\big[K^{RNA}_m+K^{GAT}_m\big]}_{\text{gene modules}}
+\underbrace{w_{750}\,K_{750}}_{\text{variable genes}}
+\underbrace{w_{nb}\,e^{\gamma c_p}\,K_{nb(p)}}_{\text{own gene and neighbours}}
+\underbrace{w_{batch}\,K_{batch}}_{\text{same lane}}
```

```math
K^{RNA}_m(a,b)=\sum_{g\in m}u_{ag}u_{bg},\quad u_{sg}=z_{sg}\sqrt{\sigma_g},\qquad
K^{GAT}_m(a,b)=\sum_{g\in m}v_{ag}v_{bg}
```

| Term | Meaning |
|---|---|
| $`K^{RNA}_m`$ | Similarity over the genes of module $`m`$. $`z`$ is the Train z-score (SD floor 0.1); $`\sqrt{\sigma_g}`$ gives variable genes more weight |
| $`K^{GAT}_m`$ | The same on the GAT view, where $`v`$ is the z-scored view with the same weight |
| $`K_{750}`$ | The 750 most variable genes plus all cognate genes |
| $`K_{nb(p)}`$ | The antibody's cognate gene and its 8 strongest network neighbours. Network A adds up to 8 CORUM complex partners |
| $`c_p`$ | Train Spearman between the antibody and its cognate RNA, standardised over antibodies. With $`\gamma=1`$, antibodies that follow their RNA lean more on $`K_{nb(p)}`$ |
| $`K_{batch}`$ | 1 if both metacells come from the same lane, otherwise 0. New in the single-cell version; absorbs staining and ambient effects |

Module kernels are scaled together, and $`K_{750}`$ and $`K_{nb(p)}`$ individually, to a mean Train diagonal of 1. Genes outside the network form one extra module.

**5.2 Module attention.** The weight of each module for each antibody comes from 8 standardised features, so only the 8 values of $`\beta`$ are learned, shared by all antibodies:

```math
\theta_{pm}=M\cdot\frac{\exp(\beta^{\top}\psi_{pm})}{\sum_{m'=1}^{M}\exp(\beta^{\top}\psi_{pm'})}
```

| From the network | From biology |
|---|---|
| 1-hop edge mass from the cognate gene to the module | Share of non-coding RNA in the module |
| 2-hop edge mass | Share of translation-related genes |
| Whether the module contains the cognate gene | RBPs in the module that bind the antibody's mRNA |
| Module size (log) | CORUM complex partners in the module |

**5.3 Ridge regression.** Train values of each antibody are turned into rank-Gaussian scores $`y_p`$, which limits the pull of outliers, and the regression has a closed form:

```math
y_{sp}=\Phi^{-1}\!\left(\frac{\mathrm{rank}(Y_{sp})-0.5}{n}\right),\qquad
\hat c_p=(K_p+\lambda I)^{-1}(y_p-\bar y_p),\qquad
\hat y_p(s)=\bar y_p+\sum_{a\in Train}K_p(s,a)\,\hat c_{pa}
```

**5.4 Cell-type fine-tuning.** If the `celltype.l2` type $`t`$ of a test metacell occurs in Train, the residual is refitted with the same kernel on that type's Train metacells $`T_t`$ and added. Types absent from Train get no correction:

```math
r_p=(y_p-\bar y_p)-K_p\hat c_p,\qquad
\hat y^{ft}_p(s)=\hat y_p(s)+K_p(s,T_t)\big(K_p(T_t,T_t)+\lambda_t I\big)^{-1}r_p(T_t)
```

**5.5 Final prediction.** The outputs of networks A and B are averaged, then mapped back to ADT units through the antibody's Train quantile function $`Q_p`$. This step is monotone:

```math
\hat Y_{sp}=Q_p\!\left(\Phi\!\left(\tfrac12\big(\hat y^{A}_{sp}+\hat y^{B}_{sp}\big)\right)\right)
```

**How settings are chosen** (inside Train only)

| Setting | Chosen by |
|---|---|
| $`\beta`$ | Gradient descent through the ridge solution, 4-fold CV grouped by `celltype.l1`, on up to 200 antibodies |
| $`w_{750}\in\{0,0.5,1\}`$, $`w_{nb}\in\{0.5,1,2\}`$, $`\gamma\in\{0,1\}`$, $`w_{batch}\in\{0,0.5\}`$, $`\lambda`$ | Grid search, 5-fold CV grouped by `celltype.l1`, on 60 antibodies and about 800 metacells |
| $`\lambda_t`$, including no fine-tuning | 5-fold CV grouped by donor, on 100 antibodies |

Folds are grouped because metacells of the same donor and cell type are near-duplicates; leave-one-out would be over-confident.

## Benchmark

### Comparison models

All models use the same metacells, splits and antibodies.

| Group | Models |
|---|---|
| Simple baselines | **M0** Train mean · **M1** `celltype.l2` mean · **M2** cognate RNA regression · **M3** ridge on 64 SVD components · **M4** M3 + all cognate RNAs |
| [T2Pdecoder](https://github.com/Lucienxy/T2Pdecoder) | **T2Pdecoder (paper)**: the published recipe, retrained on each Train split |
| T2Pdecoder mechanism study | **T2P-M0** released bulk-tumour encoder, frozen · **T2P-M1** cognate RNA control · **T2P-M2** translation priors · **T2P-M3** translation-machinery scores · **T2P-M4** RBP scores · **T2P-M5** all of these · **T2P-M6** MLP |
| Oracle ceiling (not a model) | The `celltype.l2` × donor mean, computed from half of the **test** metacells and scored on the other half. It shows how far labels alone can go |

T2P-M0 was pre-trained on bulk tumours, and only 77 of its 5,738 protein inputs exist in this panel. Its low score measures transfer, not the quality of T2Pdecoder.

**Metrics.** The main score is Spearman ρ across test metacells, computed per antibody and summarised by the median. MSE is pooled over all values and checks the level as well as the order.

### Results

<img src="code/figures/sgb_model_comparison.png" width="100%" alt="All models on three splits: median Spearman, MSE and per-protein distribution, for CLR and DSB" />

*Headline seed. Top row CLR, bottom row DSB. (a) Median per-protein ρ, (b) pooled MSE, (c) ρ distribution over antibodies. Red is scGATention (labelled GATention in all figures).*

Median per-protein ρ, as the median over 8 donor seeds:

| Model | CLR random | CLR donor-out | CLR type-out | DSB random | DSB donor-out | DSB type-out |
|---|---:|---:|---:|---:|---:|---:|
| **scGATention** | **0.920** | **0.851** | **0.772** | **0.886** | **0.837** | **0.708** |
| M4 cognate + latent ridge | 0.860 | 0.779 | 0.716 | 0.810 | 0.747 | 0.606 |
| M3 latent ridge | 0.857 | 0.775 | 0.710 | 0.803 | 0.743 | 0.596 |
| T2P-M5 (all mechanisms) | 0.827 | 0.755 | 0.661 | 0.788 | 0.735 | 0.536 |
| T2Pdecoder (paper) | 0.820 | 0.735 | 0.623 | 0.781 | 0.732 | 0.475 |
| M1 cell-type mean | 0.667 | 0.675 | n/a | 0.735 | 0.719 | n/a |
| M2 cognate RNA | 0.363 | 0.377 | 0.257 | 0.371 | 0.387 | 0.235 |
| *Oracle ceiling* | *0.874* | *0.845* | *0.845* | *0.843* | *0.801* | *0.749* |

M1 is undefined on unseen cell types because it predicts a constant.

**Order and level are different results.** scGATention ranks first on ρ everywhere, but on MSE only for DSB:

| Headline-seed MSE | CLR random | CLR donor-out | CLR type-out | DSB random | DSB donor-out | DSB type-out |
|---|---:|---:|---:|---:|---:|---:|
| scGATention | 0.0095 | 0.0155 | 0.0547 | **0.57** | **0.65** | **1.48** |
| M4 cognate + latent ridge | **0.0079** | **0.0124** | 0.0525 | 1.95 | 2.33 | 3.07 |
| T2P-M6 MLP | 0.0149 | 0.0140 | **0.0484** | 2.88 | 2.40 | 4.23 |

<img src="code/figures/sgb_observed_vs_predicted.png" width="100%" alt="Observed against predicted values for T2Pdecoder, M4 and scGATention" />

*Headline seed, `random_donor`. On DSB, scGATention halves the RMSE of M4 (0.753 against 1.398) and removes most of the off-diagonal clouds. On CLR, M4 is slightly closer in value (0.089 against 0.097).*

**The gain is spread across antibodies.** Each dot below is one antibody; dots above the diagonal favour scGATention.

<img src="code/figures/sgb_paired_vs_best_other_DSB.png" width="100%" alt="Per-antibody Spearman of scGATention against M4 on DSB" />

*DSB: better than M4 for 98%, 97% and 76% of antibodies on the three splits. CLR gives 99%, 96% and 77% ([figure](code/figures/sgb_paired_vs_best_other_CLR.png)).*

### Eight donor seeds

A seed changes both the metacell grouping and the splits, so a single run can mislead: the headline seed is 0.037 above the 8-seed median on CLR `leave_donor_out`. A difference counts as a win only if it passes this rule, where $`\Delta_s`$ is the median over antibodies of the paired difference in ρ for seed $`s`$:

```math
\Delta_s=\mathrm{median}_p\big(\rho^{scGATention}_{sp}-\rho^{rival}_{sp}\big),\qquad
\text{win}\iff \#\{s:\Delta_s>0\}\ge 6\ \text{of}\ 8\ \ \text{and}\ \ \mathrm{median}_s(\Delta_s)\ge 0.02
```

<img src="code/figures/sgb_seed_delta.png" width="100%" alt="Per-seed Spearman difference against M4, the best T2Pdecoder model and the oracle" />

*Each dot is one seed, solid coloured lines are medians, and the dotted line is the 0.02 threshold.*

| Median Δ (positive seeds) | CLR random | CLR donor-out | CLR type-out | DSB random | DSB donor-out | DSB type-out |
|---|---:|---:|---:|---:|---:|---:|
| vs M4 | +0.033 (8/8) | +0.044 (8/8) | +0.048 (8/8) | +0.048 (8/8) | +0.056 (8/8) | +0.073 (8/8) |
| vs T2P-M5 | +0.066 (8/8) | +0.081 (8/8) | +0.104 (8/8) | +0.081 (8/8) | +0.077 (8/8) | +0.145 (8/8) |
| vs oracle | +0.022 (8/8) | +0.017 (6/8) | −0.040 (1/8) | +0.021 (8/8) | +0.015 (6/8) | −0.035 (1/8) |
| Verdict vs oracle | win | undecided | **loss** | win | undecided | **loss** |

scGATention wins all 12 comparisons with M4 and T2P-M5. It also beats the oracle on `random_donor`, which means it captures variation beyond cell type and donor.

<img src="code/figures/sgb_seed_sweep_DSB.png" width="100%" alt="All models over eight donor seeds on DSB" />

*DSB, averaged over the three splits. (a) One dot per seed, bar = mean. (b) Seed × model. [CLR version](code/figures/sgb_seed_sweep_CLR.png).*

### Ablation: one network per cell type

Replacing only the GAT view with one from separate networks per `celltype.l1` did not help (`random_donor`, one seed): the median change was −0.002 on CLR and +0.000 on DSB. The shared network is kept.

## Run it

Python 3.12 and a CUDA GPU are recommended (an RTX 3060 is enough). Install the PyTorch build that matches your CUDA version first.

```bash
git clone -b scGATention https://github.com/AiJayce/GATention.git
cd GATention
pip install -r requirements.txt

# convert the Hao 2021 reference once
python code/convert_h5seurat_to_h5ad.py data/pbmc_multimodal.h5seurat data/pbmc_multimodal.h5ad

# where the annotation and T2Pdecoder files are (see Data)
export GATENTION_CPTAC_DATA=/path/to/GATention_CPTAC/data
export GATENTION_CPTAC_ROOT=/path/to/GATention_CPTAC

python code/run.py --quick            # code check on 20,000 cells; not a result
python code/run.py --t2p              # headline seed, both notebooks
python code/run.py --seeds 8 --t2p    # all eight seeds, needed for the decision rule
```

A full run of notebook 01 takes about 5 hours per seed. Finished seeds are skipped, so an interrupted run can be restarted. To use Jupyter instead, start it in `code/` and run `scGATention.ipynb`, then `scGATention_benchmark.ipynb`.

| Variable | Default | Purpose |
|---|---|---|
| `GATENTION_CPTAC_DATA` | `../GATention_CPTAC/data` | Annotation files. **Required** by notebook 01 |
| `GATENTION_CPTAC_ROOT` | `../GATention_CPTAC` | T2Pdecoder code, encoders and priors. **Required** by notebook 02 |
| `SCGAT_PROJECT` | Parent of the working directory | Repository root |
| `SCGAT_KERNEL` | `python3` | Jupyter kernel used by `run.py` |
| `SCGAT_T2P` | off | `1` fits the T2Pdecoder family; set by `--t2p` |

The two paths and the kernel can also go in `code/local_paths.json` (ignored by git) under the keys `cptac_data`, `cptac_root` and `kernel`.

## Data

Raw data and annotation files are not in the repository.

| Source | File | Use |
|---|---|---|
| [GSE164378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378) (Hao 2021) | `pbmc_multimodal.h5seurat` | PBMC CITE-seq: 161,159 cells after doublet removal, 20,729 genes, 228 antibodies (224 targets + 4 isotype controls), 8 donors, 13 lanes |
| GENCODE v36, v49 | `gencode.v*.basic.annotation.gtf.gz`, `gencode_v49_gene_biotypes.tsv` | RNA class and gene position |
| Sanger Cell Model Passports | `gene_identifiers_latest.csv.gz` | Gene symbol ↔ Ensembl ID |
| POSTAR3 | `selected_rbps.csv`, `rbp_target_site_counts.parquet`, `rbp_target_binary.parquet` | RBP edges, attention feature, T2P-M4 |
| CORUM | `corum_human_current.txt` | Complex edges and partners |
| TEDD | `gene_translation_priors.parquet` | Translation priors for T2P-M2 |
| [T2Pdecoder](https://github.com/Lucienxy/T2Pdecoder) v1.0.0 | `src/model.py`, released encoders, gene and protein lists | Comparison models |

## Files

| File | Step | Content |
|---|:---:|---|
| [`code/scGATention.ipynb`](code/scGATention.ipynb) | 01 | Model |
| [`code/scGATention_benchmark.ipynb`](code/scGATention_benchmark.ipynb) | 02 | Benchmark |
| [`code/run.py`](code/run.py), [`code/run_notebook.py`](code/run_notebook.py) | all | Command-line runner |
| [`code/convert_h5seurat_to_h5ad.py`](code/convert_h5seurat_to_h5ad.py) | 01 | Data conversion without R |
| `code/sgb_aggregation_curve*.tsv`, `code/sgb_stage1_networks*.tsv`, `code/sgb_gatention_settings*.json` | 01 | Aggregation curve, network statistics and chosen settings, per seed |
| [`code/sgb_metrics.tsv`](code/sgb_metrics.tsv), `code/sgb_per_protein.tsv` | 02 | Scores of every model; scores per antibody |
| [`code/sgb_paired.tsv`](code/sgb_paired.tsv), [`code/sgb_celltype_ablation.tsv`](code/sgb_celltype_ablation.tsv) | 02 | Paired comparisons; ablation |
| [`code/sgb_judgement.tsv`](code/sgb_judgement.tsv), `code/sgb_seed_sweep.tsv`, `code/sgb_seed_models.tsv` | 02 | Eight-seed verdicts and the scores behind them |
| [`code/figures/`](code/figures/) | all | All figures, described in [`figures/README.md`](code/figures/README.md) |

## Discussion

### 1. Potential Applications
- Estimates surface-protein levels, at metacell resolution, for PBMC RNA data without an antibody panel.
- Shows which gene modules an antibody's prediction relies on, which can suggest hypotheses about post-transcriptional control.

### 2. Methodological Advantages
- Random metacells within a stratum avoid building the RNA structure into the samples.
- Reporting CLR and DSB together shows whether a conclusion depends on the normalisation.
- The oracle ceiling separates real within-group signal from cell-type and donor labels.

### 3. Limitations
- **Unseen cell types remain open.** On `leave_celltype_out` scGATention beats every model but not the oracle.
- **CLR levels are not the best.** M4 or T2P-M6 has a lower CLR MSE on every split.
- **Not every step is split-aware.** DSB normalisation and the choice of $`k=100`$ used all cells, before the splits.
- 13 of 224 antibodies have no cognate gene in the mapping and rely on the rest of the transcriptome.
- Prior knowledge covers the panel unevenly: TEDD covers 205 antibodies, POSTAR3 only 75, and the pseudogene–parent edge type has a single edge.
- The evidence is one PBMC cohort of 8 donors; tumour and tissue data are untested.

### 4. Future Directions
- Share one prediction head across antibodies, so that unseen cell types can borrow strength.
- Move from metacells to single cells by modelling the deviation within each metacell.
- Trace prediction errors back to modules and genes, as in the bulk [Biological Finding](https://github.com/AiJayce/GATention/tree/Biological-Finding) analysis.
