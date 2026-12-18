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

## Algorithm

- **Whole-transcriptome Gene Graph:** Uses every gene that is observed and variable in the training cell lines (36,359 genes, including lncRNAs and pseudogenes), with no expression filter. Each gene is linked to its 16 most correlated genes (log1p TPM, tissue-centred) to form the candidate graph.
- **Gated GATv2 Network Learning:** A GATv2 with learnable per-edge gates (L1 penalty), a "sink" option and 16-dimensional gene embeddings is trained to reconstruct masked gene expression from neighbouring genes. The gates decide which candidate edges stay in the network.
- **Edge Selection and Leiden Modules:** For each gene, the 4 neighbours with the highest gate × correlation score are kept (119,415 edges). Leiden clustering splits the network into 336 gene modules at a resolution chosen by stability, held-out coherence and a no-giant-module rule.
- **Cell-specific GAT View:** For each cell line, the trained GAT re-predicts every gene from its neighbours using that cell line's own edge attention. This gives a second, network-smoothed view of the transcriptome.
- **Module Kernels with GAT Module Attention:** Each protein's kernel is a weighted sum of module kernels (RNA + GAT view). The weights come from a softmax over 4 GAT-graph features of each protein–module pair (1-hop and 2-hop edge mass, own-module flag, module size), so only 4 attention parameters (β) are learned.
- **Cognate-adaptive Neighbour Kernel:** A kernel on the protein's own gene and its 8 strongest GAT neighbours is added. Its weight grows with how well the protein tracks its own RNA in the training data.
- **Rank-Gauss Kernel Ridge Regression:** Each protein is trained on rank-Gaussian scores and mapped back to its training distribution. All settings are chosen by tissue-grouped cross-validation inside the training set.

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

<img src="figures/overview/benchmark_model_comparison.png" width="100%" alt="Benchmark against T2Pdecoder models" />

- **Benchmark Performance:** Against T2Pdecoder (paper) and the seven T2Pdecoder mechanism-study models (M0–M6), GATention ranks first on all three splits (median ρ 0.676 / 0.607 / 0.644) and wins all 8 extra held-out-tissue splits (mean 0.585, SD 0.014).

<img src="figures/overview/reason_own_module.png" width="100%" alt="Failure proteins concentrated in the ribosome module" />

- **Biological Interpretation:** The hardest proteins to predict are concentrated in the ribosome module (module 120). Their residuals move together, which points to a protein-level shared factor (complex stoichiometry) that RNA alone does not carry.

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
- Selects all settings with tissue-grouped cross-validation, which avoids the optimistic tuning that leave-one-out gives when cell lines of the same tissue predict each other.
- Gives an exact additive decomposition of each prediction, not a post-hoc approximation.

### 3. Limitations
- The GAT graph was trained once on RNA from the main notebook's Train cell lines. No protein values were used, but some test cell lines of other splits may have contributed RNA to the graph structure.
- The benchmark uses a 300-protein pilot panel of highly expressed, mostly housekeeping proteins.
- "Helps" or "hurts" in the biological analysis refers to prediction, not to evidence of translational regulation.

### 4. Future Directions
- Predict protein complexes (such as the ribosome) jointly, as a shared complex factor plus protein-specific deviations.
- Let module attention depend on cell-line lineage, so lineage marker modules do not mislead predictions in other lineages.
- Add RNA quality control before training, and validate on tumour proteomics (CPTAC).
