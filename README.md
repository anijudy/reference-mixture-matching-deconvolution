# Evaluating reference-mixture matching in cell-type deconvolution

This repository is a curated, in-progress code release for Zhao, Vestal, and Moore, *Evaluating reference-mixture matching in cell-type deconvolution with single-cell RNA-seq references*, *Briefings in Bioinformatics* (2026), [bbag184](https://doi.org/10.1093/bib/bbag184).

The study evaluates CIBERSORTx, MuSiC/MuSiC2, BLADE, InstaPrism, DISSECT, and Scaden across matched, mismatched, and mixed scRNA-seq reference conditions. It includes a 10-split pseudo-bulk simulation study and a real PBMC bulk RNA-seq evaluation against flow-cytometry estimates.

## Repository layout

- `scripts/01_simulation/`: 10-split simulation workflow, organized into input preparation, deconvolution, and evaluation stages.
- `scripts/02_real_bulk/`: Salmon-based real PBMC bulk-data workflow, organized into input preparation, deconvolution, and evaluation stages.
- `scripts/03_publication/`: publication-output scripts, currently the supplementary tables.

The repository intentionally excludes raw data, processed intermediate data, trained models, generated results, scheduler logs, and notebook checkpoints. Public data-access instructions, environments, configuration files, and a complete figure/table mapping will be added as the analysis is consolidated.

The currently available software audit is recorded in [environment/SOFTWARE_SETTINGS.md](environment/SOFTWARE_SETTINGS.md).

## Data sources

- Lupus and healthy-control PBMC scRNA-seq data: GEO [GSE174188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174188).
- PBMC bulk RNA-seq and flow-cytometry evaluation data: GEO [GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011).

## Credentials

No credentials belong in this repository. The CIBERSORTx scripts require `CIBERSORTX_USERNAME` and `CIBERSORTX_TOKEN` to be set in the execution environment.

## Configuration

Set `PROJECT_ROOT` to the local analysis workspace containing the `data/` and `results/` directories before running a script:

```bash
export PROJECT_ROOT=/path/to/analysis-workspace
```

The repository contains no machine-specific paths or credentials.
