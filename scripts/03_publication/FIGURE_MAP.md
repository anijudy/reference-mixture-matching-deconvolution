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
| Supplementary Figure 3 | Old one-run simulated bulk scatterplot, normal reference and normal mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/normal_ref_normal_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 4 | Old one-run simulated bulk scatterplot, normal reference and lupus mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/normal_ref_managed_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 5 | Old one-run simulated bulk scatterplot, lupus reference and lupus mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/managed_ref_managed_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 6 | Old one-run simulated bulk scatterplot, lupus reference and normal mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/managed_ref_normal_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 7 | Old one-run simulated bulk scatterplot, combined 20 reference and normal mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/combined20_ref_normal_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 8 | Old one-run simulated bulk scatterplot, combined 20 reference and managed/lupus mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/combined20_ref_managed_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 9 | Accidental duplicate in the submitted supplement: caption says combined 20 reference and lupus mixture, but embedded plot content matches Supplementary Figure 10 | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/combined40_ref_normal_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 10 | Old one-run simulated bulk scatterplot, combined 40 reference and normal mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/combined40_ref_normal_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
| Supplementary Figure 11 | Old one-run simulated bulk scatterplot, combined 40 reference and lupus mixture | Submitted old-run output: `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods/combined40_ref_managed_mix_deconv_performance.pdf`; split-01 proxy script: `scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R` |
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

Supplementary Figures 3-11 are estimates-vs-truth scatterplots from an older
single-run lupus simulation, before the final 10-split design. They are mapped to
the submitted old-run PDFs under `$PROJECT_ROOT/results/Lupus_Summary/V5_6Methods`.
Those plots should be treated as submitted-output provenance, not as figures
generated from the final cached 10-split summary RDS files used for Figures 2-4
and Supplementary Figure 1.

To generate runnable split-01 proxy plots for Supplementary Figures 3-11 using
the final split folder structure, run
`scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R`.
The script defaults to `SPLIT_ID=split01`, expects completed outputs under
`$PROJECT_ROOT/results_splits/split01`, expects truth files under
`$PROJECT_ROOT/data/lupus_splits/split01/truth/subject_info`, and writes to
`$PROJECT_ROOT/results_splits/split01/Publication_Figures` unless
`FIGURE_OUTPUT_DIR` is set.

The submitted Supplementary Figures 9 and 10 are accidental duplicates. The
split-01 proxy generator preserves that numbering by writing separate FS9 and
FS10 files for the same combined 40 reference and normal-mixture condition.

By default, simulation summaries and figures are read from and written to
`$PROJECT_ROOT/results_splits/Summary`, and real-bulk figures are written to
`$PROJECT_ROOT/results/Publication_Figures`. Set `SIMULATION_SUMMARY_DIR` to read
simulation summary RDS files from another directory. Set `FIGURE_OUTPUT_DIR` to
override figure output directories.

## Real-Bulk Supplementary Figure Outputs

`scripts/02_real_bulk/03_evaluate_results/02_generate_real_bulk_figures.R`
generates the following supplementary figure files. If `FIGURE_OUTPUT_DIR` is
set, they are written there; otherwise they are written to
`$PROJECT_ROOT/results/Publication_Figures`.

| Output | Generated file |
| --- | --- |
| Supplementary Figure 12 | `FS12_RealBulk_Scatterplot_Normal_Ref.png` |
| Supplementary Figure 13 | `FS13_RealBulk_Scatterplot_Lupus_Ref.png` |
| Supplementary Figure 14 | `FS14_RealBulk_Scatterplot_Combined20_Ref.png` |
| Supplementary Figure 15 | `FS15_RealBulk_Scatterplot_Combined40_Ref.png` |
| Supplementary Figure 16 | `FS16_RealBulk_RMSE_Boxplots.png` |
| Supplementary Figure 17 | `FS17_RealBulk_RMSE_Boxplots_byMethod.png` |
| Supplementary Figure 18 | `FS18_RealBulk_Pearson_Heatmap.png` |
| Supplementary Figure 19 | `FS19_RealBulk_LinsCCC_Heatmap.png` |

## Split-01 Proxy Outputs for Supplementary Figures 3-11

`scripts/01_simulation/03_evaluate_results/05_generate_split_scatterplots.R`
generates the following proxy files from a completed split-01 run.

| Output | Generated file |
| --- | --- |
| Supplementary Figure 3 proxy | `FS3_Split01_NormalRef_NormalMix_Scatterplot.png` |
| Supplementary Figure 4 proxy | `FS4_Split01_NormalRef_LupusMix_Scatterplot.png` |
| Supplementary Figure 5 proxy | `FS5_Split01_LupusRef_LupusMix_Scatterplot.png` |
| Supplementary Figure 6 proxy | `FS6_Split01_LupusRef_NormalMix_Scatterplot.png` |
| Supplementary Figure 7 proxy | `FS7_Split01_Combined20Ref_NormalMix_Scatterplot.png` |
| Supplementary Figure 8 proxy | `FS8_Split01_Combined20Ref_LupusMix_Scatterplot.png` |
| Supplementary Figure 9 proxy | `FS9_Split01_Combined40Ref_NormalMix_Scatterplot.png` |
| Supplementary Figure 10 proxy | `FS10_Split01_Combined40Ref_NormalMix_Scatterplot.png` |
| Supplementary Figure 11 proxy | `FS11_Split01_Combined40Ref_LupusMix_Scatterplot.png` |

## Main Tables

| Output | Script |
| --- | --- |
| Table 2 runtime summary | `scripts/01_simulation/03_evaluate_results/01_summarize_runtime.R` |

## Supplementary Tables

| Output | Script |
| --- | --- |
| Supplementary table describing the reference and simulated-mixture data | `scripts/03_publication/01_generate_supplementary_table_1.Rmd` |
| Supplementary table describing the lupus single-cell subset | `scripts/03_publication/02_generate_supplementary_table_2.Rmd` |
