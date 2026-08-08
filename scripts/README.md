# Script organization

The first number identifies the published analysis workflow; the second identifies its execution stage. Original script filenames retain their numeric prefixes where they encode order within a stage.

- `01_simulation/01_prepare_inputs/`: create donor splits, single-cell references, and pseudo-bulk mixtures.
- `01_simulation/02_run_deconvolution/`: run CIBERSORTx, MuSiC2, BLADE, InstaPrism, DISSECT, and Scaden.
- `01_simulation/03_evaluate_results/`: summarize runtime, create cached simulation metric RDS files, and generate simulation figures from those cached summaries.
- `02_real_bulk/01_prepare_inputs/`: prepare Salmon-derived bulk inputs for BLADE, Scaden, and DISSECT.
- `02_real_bulk/02_run_deconvolution/`: run the real PBMC bulk deconvolution analyses.
- `02_real_bulk/03_evaluate_results/`: generate the published real PBMC bulk figures from completed deconvolution outputs.
- `03_publication/`: publication maps and supplementary-table scripts.
