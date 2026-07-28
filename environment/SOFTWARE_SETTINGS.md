# Software settings

This is a portable record of the Conda environments inspected during repository preparation. It deliberately excludes machine-specific installation prefixes, credentials, and dataset locations.

## BLADE

Purpose: BLADE simulation and real-bulk deconvolution scripts.

- Python 3.13.5
- NumPy 2.2.6
- pandas 2.3.0
- SciPy 1.16.0
- Declared packages: `joblib`, `jupyter`, `multiprocess`, `numba`, `numpy`, `pip`, `qgrid`, `scikit-learn`, `scipy`, `seaborn`, `time`, `ipykernel`, and `jupyterlab`.

## DISSECT

Purpose: DISSECT simulation and real-bulk deconvolution scripts.

- Python 3.9.23
- AnnData 0.8.0
- Scanpy 1.9.1
- NumPy 1.26.3
- pandas 1.4.3
- SciPy 1.13.1
- Declared packages: `python=3.9` and `ipykernel`.

## R/MuSiC

Purpose: MuSiC/MuSiC2 and R-based analysis scripts.

- Python 3.10.18
- Declared package: `python=3.10`.

The R package versions used by the original analysis still need to be recorded from the laptop or the R installation used to execute the final paper workflow.

## Toolbox

Purpose: general analysis tools, Git LFS, Scanpy utilities, and R support.

- Python 3.11.8
- R 4.4.3
- TensorFlow 2.19.0
- Scanpy 1.11.4
- AnnData 0.11.4
- NumPy 1.26.4
- pandas 2.2.3
- SciPy 1.15.3
- Git LFS 3.6.1

Declared packages include `r-base`, `git-lfs`, `scanpy`, `r-xml2`, `r-ragg`, `r-bisquerna`, `jupyter`, `sra-tools`, and `pysradb`.

## Reproduction note

These environments are an audit record, not yet a fully reproducible lockfile. Before the public release, export each final environment without its prefix and add any method-specific packages installed outside Conda. For example:

```bash
conda env export --no-builds --name <environment-name> | sed '/^prefix:/d' > environment/<environment-name>.yml
```

Record the R package versions with:

```r
installed.packages()[, c("Package", "Version")]
```
