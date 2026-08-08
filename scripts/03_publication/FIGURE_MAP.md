# Publication Figure Map

This table maps the published paper figures to the scripts that generate them.
Set `PROJECT_ROOT` to the analysis workspace containing `data/`, `results/`, and
`results_splits/` before running the scripts.

The figure scripts below are the ones that follow the published legends most
closely: the simulation script summarizes median RMSE and median correlation
metrics across the 10 splits, and the real-bulk script reproduces the shared-axis
RMSE panel, method-specific-axis RMSE panel, and Pearson-correlation heatmap.
The Rmd files in this folder generate supplementary tables, not figure panels.

| Output | Description | Script |
| --- | --- | --- |
| Figure 1 | Study design schematic | Created as an illustration outside the analysis pipeline |
| Figure 2 | Simulation median RMSE, shared y-axis | `scripts/01_simulation/03_evaluate_results/04_generate_simulation_figures.R` |
| Figure 3 | Simulation median RMSE, method-specific y-axis | `scripts/01_simulation/03_evaluate_results/04_generate_simulation_figures.R` |
| Figure 4 | Simulation median Lin's CCC heatmap | `scripts/01_simulation/03_evaluate_results/04_generate_simulation_figures.R` |
| Figure 5 | Real bulk RMSE, shared y-axis | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Figure 6 | Real bulk RMSE, method-specific y-axis | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Figure 7 | Real bulk Pearson correlation heatmap | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 1 | Simulation median Pearson correlation heatmap | `scripts/01_simulation/03_evaluate_results/04_generate_simulation_figures.R` |
| Supplementary Figure 2 | Real bulk Lin's CCC heatmap | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 12 | Real bulk estimates-vs-truth scatterplots, normal reference | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 13 | Real bulk estimates-vs-truth scatterplots, lupus reference | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 14 | Real bulk estimates-vs-truth scatterplots, combined 20 reference | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 15 | Real bulk estimates-vs-truth scatterplots, combined 40 reference | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 16 | Real bulk RMSE after rescaling ground-truth proportions to sum to 1 | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 17 | Real bulk RMSE, method-specific y-axis, after rescaling ground-truth proportions to sum to 1 | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 18 | Real bulk Pearson correlation heatmap after rescaling ground-truth proportions to sum to 1 | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 19 | Real bulk Lin's CCC heatmap after rescaling ground-truth proportions to sum to 1 | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |

Run `scripts/01_simulation/03_evaluate_results/03_summarize_simulation_metrics.R`
once on a machine that has completed `results_splits/` outputs. That creates
`rmse_all_splits.rds`, `median_all_splits.rds`, `ccc_all_splits.rds`, and
`pearson_all_splits.rds`. Then
`scripts/01_simulation/03_evaluate_results/04_generate_simulation_figures.R`
recreates Figures 2-4 and Supplementary Figure 1 from those cached summaries
without rerunning simulation or deconvolution.

Supplementary Figures 3-11 are estimates-vs-truth scatterplots from one selected
completed simulation split. They require split-level deconvolution outputs, not
the cached cross-split summary RDS files used for Figures 2-4 and Supplementary
Figure 1. Do not regenerate them on a laptop unless those completed split-level
outputs are available locally.

By default, simulation summaries and figures are read from and written to
`$PROJECT_ROOT/results_splits/Summary`, and real-bulk figures are written to
`$PROJECT_ROOT/results/Publication_Figures`. Set `SIMULATION_SUMMARY_DIR` to read
simulation summary RDS files from another directory. Set `FIGURE_OUTPUT_DIR` to
override figure output directories.

## Main Tables

| Output | Script |
| --- | --- |
| Table 2 runtime summary | `scripts/01_simulation/03_evaluate_results/01_summarize_runtime.R` |

## Supplementary Tables

| Output | Script |
| --- | --- |
| Supplementary table describing the reference and simulated-mixture data | `scripts/03_publication/01_generate_supplementary_table_1.Rmd` |
| Supplementary table describing the lupus single-cell subset | `scripts/03_publication/02_generate_supplementary_table_2.Rmd` |
