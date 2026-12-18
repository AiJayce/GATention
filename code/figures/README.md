# Figures

The notebooks save these themselves via `show_figure(fig, name)` -> `figures/sgb_<name>.png`.
Re-running a notebook overwrites them, so do not rename them.

## scGATention.ipynb — algorithm
| file | content |
|---|---|
| sgb_adt_targets.png | CLR vs DSB: marker separation within lane, coupling with ADT depth, the antibody-axis compositional constraint, DSB background vs mean count |
| sgb_metacells.png | metacell QC: cognate-gene detection before and after aggregation, cells per metacell, composition by donor, RNA mean vs variance |
| sgb_aggregation_curve.png | cognate RNA-protein Spearman vs cells per metacell (all metacells, within-celltype residual) and the sample count n against the kernel regime |

## scGATention_benchmark.ipynb — benchmark
Laid out to match `01_trans2prot/GATention_CPTAC/code/CPTAC_benchmark.ipynb` 7-1 to 7-4.

| file | content |
|---|---|
| sgb_model_comparison.png | every model, one row per ADT target: (a) median protein-wise Spearman per split, (b) pooled MSE per split, (c) per-protein Spearman distribution |
| sgb_paired_vs_best_other_CLR.png, _DSB.png | (a)-(c) per-protein Spearman of GATention against the strongest rival, one panel per split; (d) the distribution of that difference on leave_celltype_out against several models |
| sgb_observed_vs_predicted.png | observed vs predicted hexbin density on random_donor for T2Pdecoder (paper), the strongest rival and GATention; one row per ADT target |
| sgb_seed_sweep_CLR.png, _DSB.png | (a) every model over the donor seeds, dots one seed and bar the mean; (b) donor seed x model heat map |
| sgb_seed_delta.png | per-seed median Spearman difference of GATention against each rival, one panel per (ADT target, split), with the 0.02 decision line |
