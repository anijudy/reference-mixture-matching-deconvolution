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
| Figure 2 | Simulation median RMSE, shared y-axis | `scripts/01_simulation/03_evaluate_results/05_generate_simulation_figures.R` |
| Figure 3 | Simulation median RMSE, method-specific y-axis | `scripts/01_simulation/03_evaluate_results/05_generate_simulation_figures.R` |
| Figure 4 | Simulation median Lin's CCC heatmap | `scripts/01_simulation/03_evaluate_results/05_generate_simulation_figures.R` |
| Figure 5 | Real bulk RMSE, shared y-axis | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Figure 6 | Real bulk RMSE, method-specific y-axis | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Figure 7 | Real bulk Pearson correlation heatmap | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |
| Supplementary Figure 1 | Simulation median Pearson correlation heatmap | `scripts/01_simulation/03_evaluate_results/05_generate_simulation_figures.R` |
| Supplementary Figure 2 | Real bulk Lin's CCC heatmap | `scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R` |

By default, simulation figures are written to
`$PROJECT_ROOT/results_splits/Summary`, and real-bulk figures are written to
`$PROJECT_ROOT/results/Publication_Figures`. Set `FIGURE_OUTPUT_DIR` to override
the real-bulk figure output directory.

## Supplementary Tables

| Output | Script |
| --- | --- |
| Supplementary table describing the reference and simulated-mixture data | `scripts/03_publication/01_generate_supplementary_table_1.Rmd` |
| Supplementary table describing the lupus single-cell subset | `scripts/03_publication/02_generate_supplementary_table_2.Rmd` |
