# scGATention: GATention for single-cell surface protein

**scGATention** predicts surface-protein (ADT) abundance from the transcriptome of the same single cells. It is the [GATention](../../tree/main) method carried from bulk cancer cell lines to CITE-seq: cells are pooled into metacells, two gated GATv2 networks are learned over the whole transcriptome, Leiden splits them into modules, and each antibody is predicted by a kernel ridge regression whose kernel is an attention-weighted sum of module kernels.

## Algorithm

- **Metacells, not cells:** Single cells are too sparse for a gene–gene correlation graph. Cells are pooled in groups of 100 **at random inside a (donor, lane, `celltype.l2`) stratum** — never by kNN, which would borrow the very structure being predicted. 2,125 metacells from 159,316 cells (98.9%). Aggregation raises the cognate RNA–protein Spearman from 0.09 at the single-cell level to 0.32.
- **Two ADT targets, kept apart to the end:** **CLR** (centered log ratio) is what the reference paper used, but its values sum to a near-constant within a cell, which inflates prediction scores. **DSB** (denoised and scaled by background) is rebuilt from raw counts with a per-lane, per-antibody two-component Gaussian mixture, because the public file has no empty droplets. Every table and figure reports both.
- **Two gated GATv2 networks:** **(A)** protein-coding RNA, and **(B)** BioGAT over all 20,729 RNAs, whose attention also sees **7 edge types** (correlation, RBP binding, pseudogene–parent, antisense–sense, CORUM complex, bidirectional promoter, neighbouring gene) and **14 node facts** (RNA class, translation role, panel cognate, complex member). Inputs are centred **within `celltype.l1`**, so the network learns covariation inside a cell type rather than the contrast between cell types.
- **Metacell-specific GAT view:** For each metacell the trained GAT re-predicts every gene from its neighbours with that metacell's own edge attention, giving a second, network-smoothed view of the transcriptome.
- **Module kernels with module attention:** Each antibody's kernel is a weighted sum of module kernels (RNA + GAT view) plus a top-750 kernel, a cognate-adaptive neighbour kernel and a batch kernel. The weights are a softmax over 8 module-attention features, so only 8 parameters are learned.
- **Cell-type fine-tuning:** The last step refits per `celltype.l2` when that cell type is present in Train. All settings are chosen by **donor-grouped** cross-validation inside Train — same-donor metacells are near-duplicates, and leave-one-out is badly over-confident with them.

## Key Novelty

- **An oracle ceiling, not just baselines:** The `celltype.l2 × donor` group mean, fitted on half the test metacells and scored on the other half, is the best any predictor can do knowing only which cell type and donor a metacell came from. It makes "the model works" a falsifiable claim rather than a comparison against weak baselines.
- **Two normalisations as a control, not a preference:** CLR and DSB are carried in parallel precisely because CLR's compositional constraint flatters any predictor. A conclusion counts only when the model ordering is the same under both.
- **A pre-registered decision rule:** A difference counts as a win only when **≥ 6 of 8 donor seeds are positive and the median difference is ≥ 0.02**. A seed changes the metacell grouping *and* the splits, so one run understates the variance — the headline seed is optimistic by 0.037 on `leave_donor_out`.
- **Honest porting of the bulk comparison models:** The T2Pdecoder family was built for bulk tumour proteomics. The paper recipe ports fully; the frozen pan-cancer CLIP encoder does not, and is reported on its own as a transfer check rather than quietly used as a baseline.

## Model Strengths

<img src="code/figures/overview/metacell_aggregation.png" width="100%" alt="Cognate RNA-protein correlation against cells per metacell" />

- **Aggregation Makes the Problem Learnable:** At the single-cell level a protein barely tracks its own RNA (ρ 0.09). Pooling 100 cells lifts it to 0.32 while keeping 2,125 samples — enough for kernel regression over the whole transcriptome, and the within-cell-type residual correlation survives, so the gain is not just cell-type averaging.

<img src="code/figures/overview/benchmark_model_comparison.png" width="100%" alt="All models on three splits and both ADT scales" />

- **Benchmark Performance:** Against 5 simple baselines, the T2Pdecoder paper recipe and the 7 mechanism-study models (M0–M6), scGATention ranks first on every split and both ADT scales — median ρ (CLR / DSB) 0.920 / 0.886 on `random_donor`, 0.851 / 0.837 on `leave_donor_out`, 0.772 / 0.708 on `leave_celltype_out`, as the 8-seed median.

<img src="code/figures/overview/observed_vs_predicted.png" width="100%" alt="Observed against predicted density for three models" />

- **Right Level, Not Just Right Order:** Spearman hides shrinkage. On DSB the T2Pdecoder recipe's cloud tilts away from the diagonal (RMSE 1.760) and the best simple baseline follows at 1.398, while scGATention sits on it at **0.753**. On `leave_celltype_out` its MSE is lower than the oracle ceiling's (1.48 vs 2.39) even where the ceiling wins on rank.

<img src="code/figures/overview/seed_sweep.png" width="100%" alt="Every model over eight donor seeds" />

- **Robust Across Donor Seeds:** Over 8 seeds scGATention wins **all 12 cells** against the strongest simple baseline and against the best T2Pdecoder model, 8/8 seeds positive every time, with the smallest margin (+0.033) still 1.6× the decision threshold. It also beats the oracle ceiling on `random_donor` (8/8).

## Workflow

| Step | Process | Notebook | Description |
|:---:|---|---|---|
| **01** | [**scGATention Model**](../../tree/scGATention) | [`scGATention.ipynb`](code/scGATention.ipynb) | Hao 2021 PBMC CITE-seq profiling, the two ADT targets (CLR and DSB), metacell construction and the aggregation sweep, the three splits, the two gated GATv2 networks, and the kernel regression that writes the predictions. Scores nothing. |
| **02** | [**Benchmark**](../../tree/scGATention) | [`scGATention_benchmark.ipynb`](code/scGATention_benchmark.ipynb) | Reads that cache and scores it against 13 other models, with the oracle ceiling, per-protein paired comparisons, observed-vs-predicted density, an 8-seed sweep and the decision rule. Never reads the raw data. |

The line between the two is the cache directory `code/scgat_benchmark_cache/`. Because the benchmark cannot reach the raw data, evaluation can be redone cheaply and the two halves cannot drift apart.

```bash
pip install -r requirements.txt
python code/run.py --quick            # code check on a 20,000-cell subsample, about a minute
python code/run.py                    # the real run: algorithm, then benchmark
python code/run.py --seeds 8 --t2p    # the eight donor seeds the decision rule needs
```

## Repository Layout

| File | Step | Description |
|---|---|---|
| [`scGATention.ipynb`](code/scGATention.ipynb) | 01 | Metacells, ADT targets, the two networks, the kernel regression |
| [`scGATention_benchmark.ipynb`](code/scGATention_benchmark.ipynb) | 02 | 14 models, the oracle ceiling, figures and the decision rule |
| [`run.py`](code/run.py) | all | Command-line entry point: stages, seeds, QUICK mode, resume |
| [`run_notebook.py`](code/run_notebook.py) | all | Executes a notebook cell by cell, writing it back after each one |
| [`convert_h5seurat_to_h5ad.py`](code/convert_h5seurat_to_h5ad.py) | 01 | Converts the Hao 2021 `.h5seurat` reference to AnnData without R |
| `code/sgb_metrics.tsv`, `code/sgb_per_protein.tsv` | 02 | Every model × split × ADT scale; per-antibody scores |
| `code/sgb_judgement.tsv`, `code/sgb_seed_sweep.tsv`, `code/sgb_seed_models.tsv` | 02 | The 8-seed decision rule and the sweep behind it |
| `code/sgb_paired.tsv`, `code/sgb_celltype_ablation.tsv` | 02 | Per-protein paired comparisons; the cell-type network ablation |
| `code/sgb_stage1_networks*.tsv`, `code/sgb_aggregation_curve*.tsv` | 01 | Network statistics per split and seed; the aggregation sweep |
| [`figures/`](code/figures/) | all | Figures the notebooks write, described in [`figures/README.md`](code/figures/README.md) |
| [`requirements.txt`](requirements.txt) | all | Python packages used |

Caches (`code/scgat_benchmark_cache*/`, `code/scgat_gatention_graphs*/`, about 13 GB) and the raw data are not in the repository.

## Data

| Source | File | Use |
|---|---|---|
| [GSE164378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378) (Hao 2021) | `pbmc_multimodal.h5seurat` | PBMC CITE-seq reference: 161,159 cells × 20,729 genes, 228 antibodies, 8 donors, 13 lanes |
| GENCODE v36 / v49 | `gencode.v*.basic.annotation.gtf.gz`, `gencode_v49_gene_biotypes.tsv` | RNA class and gene position for network (B) |
| POSTAR3 | `rbp_target_binary.parquet`, `rbp_target_site_counts.parquet` | RBP binding edges and the H6 feature |
| CORUM | `corum_human_current.txt` | Protein-complex edges and the complex-partner kernel |
| TEDD | `gene_translation_priors.parquet` | Translation priors for the H1 feature |
| [T2Pdecoder](https://github.com/Lucienxy/T2Pdecoder) v1.0.0 | `src/model.py`, released CLIP encoders, gene and protein lists | The comparison models |

Raw data are not included. Convert the reference once, then point the environment variables at the annotation files:

```bash
python code/convert_h5seurat_to_h5ad.py data/pbmc_multimodal.h5seurat data/pbmc_multimodal.h5ad
```

| Variable | Default | Needed by |
|---|---|---|
| `SCGAT_PROJECT` | the parent of the working directory | both notebooks |
| `GATENTION_CPTAC_DATA` | a sibling checkout's `data/` | network (B) in step 01 |
| `GATENTION_CPTAC_ROOT` | the same checkout | the T2Pdecoder family in step 02 |
| `SCGAT_KERNEL` | `python3` | the Jupyter kernel both notebooks run in |

Instead of environment variables you can drop a `code/local_paths.json` (ignored by git) with the keys `cptac_data`, `cptac_root` and `kernel`; both notebooks and `run.py` read it when the variables are unset.

Without the last two, the notebook still runs end to end on network (A); the biological network and the T2Pdecoder comparison are skipped.

## Discussion

### 1. Potential Applications
- Fills in surface-protein levels for single-cell RNA data that has no antibody panel, at metacell resolution.
- Gives a per-module decomposition of each antibody's prediction, which can suggest where post-transcriptional control sits for a surface marker.
- The oracle ceiling doubles as a diagnostic: an antibody that no model beats the ceiling on is one whose variation is a cell-type label, not a transcriptional state.

### 2. Methodological Advantages
- Random within-stratum metacells keep the aggregation from importing the answer, which kNN metacells would.
- Reporting CLR and DSB side by side turns the normalisation choice into a control rather than a hidden assumption.
- The decision rule is fixed before the seeds are run, so a close result is reported as undecided instead of being argued either way.
- All networks, modules and hyper-parameters are fitted inside Train for each split, so no test metacell touches the graph.

### 3. Limitations
- **Unseen cell types are unsolved.** `leave_celltype_out` is the one split where the oracle ceiling wins (−0.040 CLR, −0.035 DSB, 1 of 8 seeds positive). A per-cell-type network variant was tried and changed nothing (−0.002 CLR, +0.000 DSB), which points at the protein axis rather than the gene networks.
- 13 of the 224 antibodies have no cognate gene in the panel mapping and fall back to transcriptome-only features.
- A few antibodies have negative $R^2$ on `leave_celltype_out`, because calibration uses the Train distribution; rankings are unaffected.
- The external priors cover a surface panel only partly: TEDD reaches 205 of 224 antibodies, POSTAR3 only 75, so the H6 mechanism model is close to its own control.
- One cohort, one tissue. Whether the metacell size and the DSB background model transfer to tumour or tissue CITE-seq is untested.

### 4. Future Directions
- Move the protein axis from per-antibody kernel ridge to a shared inductive head, so an unseen cell type can borrow strength across antibodies — the most likely route past the ceiling on `leave_celltype_out`.
- Predict at single-cell resolution by treating the metacell prediction as a prior and modelling the within-metacell deviation.
- Apply the reverse-attention error tracing from the [Biological Finding](../../tree/Biological-Finding) step to the surface panel, where the failure set is not the ribosomal proteins seen in bulk.
