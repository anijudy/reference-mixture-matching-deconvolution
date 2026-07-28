# Script organization

The first number identifies the published analysis workflow; the second identifies its execution stage. Original script filenames retain their numeric prefixes where they encode order within a stage.

- `01_simulation/01_prepare_inputs/`: create donor splits, single-cell references, and pseudo-bulk mixtures.
- `01_simulation/02_run_deconvolution/`: run CIBERSORTx, MuSiC2, BLADE, InstaPrism, DISSECT, and Scaden.
- `01_simulation/03_evaluate_results/`: calculate performance metrics, create the simulation figures, and summarize runtime.
- `02_real_bulk/01_prepare_inputs/`: prepare Salmon-derived bulk inputs for BLADE, Scaden, and DISSECT.
- `02_real_bulk/02_run_deconvolution/`: run the real PBMC bulk deconvolution analyses.
- `02_real_bulk/03_evaluate_results/`: compare estimates with flow-cytometry measurements.
- `03_publication/01_supplementary_tables/`: prepare Supplementary Tables 1 and 2.

Figure-generation scripts will be incorporated after the laptop copy is inventoried.
