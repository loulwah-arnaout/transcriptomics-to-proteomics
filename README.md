# Relating Transcriptomics to Protein Abundance

Code accompanying the published paper:

**Arnaout, L., Helms, V., & Papazian, A. (2026).** [Relating Transcriptomics to Protein Abundance Reveals Self-Driven vs. Interactor-Driven Proteins](https://doi.org/10.1002/pro.70806). *Protein Science*.

This repository contains the linear regression training script and Python dependencies used to predict protein abundance from transcriptomic data and protein–protein interaction (PPI) networks across 10 CPTAC cancer cohorts.

The complete published archive, including processed data, gene-specific input files, and trained models, is available on [Zenodo](https://doi.org/10.5281/zenodo.21417532).

## Repository contents

- `train_linear_models.py`: Trains gene-specific linear regression models, performs 5-fold cross-validation, computes coefficient p-values and bootstrap confidence intervals, and saves trained models.
- `requirements.txt`: Python packages required to run the script.

## Data

The processed CPTAC transcriptomic and proteomic datasets are available in the Zenodo archive under `data/cptac_dataframes/`.

The gene-specific model inputs are provided under `data/gene_files_STRING800/`, with the list of 5,447 analyzed genes in `data/genes_analyzed.txt`.

For each target gene, the input files contain:

- The transcript abundance of the target gene
- Transcript abundances of its STRING interaction partners
- Cancer type and disease status (tumor or normal)
- The corresponding protein abundance as the response variable

Interaction partners were retrieved using the STRING API for human proteins (taxon 9606), with a minimum combined interaction score of 800, and restricted to genes within the analysis set.

## Model training

Install the required Python packages:

```bash
pip install -r requirements.txt
```

Download the gene-specific input files from [Zenodo](https://doi.org/10.5281/zenodo.21417532) and place them under `data/gene_files_STRING800/`.

Run the training script:

```bash
python train_linear_models.py \
    --data_dir data/gene_files_STRING800 \
    --model_dir models \
    --results_dir results
```

To exclude each gene's own transcript from the predictors, add the `--drop_self` flag.

For each gene, the script performs 5-fold cross-validation and reports the Pearson correlation between observed and predicted protein abundance. The model is subsequently fitted to the full dataset to obtain regression coefficients, coefficient p-values, and bootstrap confidence intervals.

The trained models reported in the paper are also available directly from the Zenodo archive under `models/`.

## Citation and license

If you use these materials, please cite the [associated publication](https://doi.org/10.1002/pro.70806).

The published research materials are archived on [Zenodo](https://doi.org/10.5281/zenodo.21417532) under the [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/).
