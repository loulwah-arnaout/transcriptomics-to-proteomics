# Relating Transcriptomics to Protein Abundance

This repository contains the scripts, processed data, and trained models used in the manuscript

*Relating Transcriptomics to Protein Abundance Reveals Self-Driven vs. Interactor-Driven Proteins*

The repository includes:

* `download_and_preprocess_data.py`: downloads the CPTAC transcriptomic and proteomic datasets using the `cptac` Python package and performs the preprocessing described in the manuscript.
* `data/cptac_dataframes/`: processed transcriptomic and proteomic CPTAC data produced by `download_and_preprocess_data.py`.
* `data/gene_files_STRING800/`: gene-specific input files used to train the models reported in the manuscript.
* `data/genes_analyzed.txt`: list of the 5,447 genes included in the analysis.
* `train_linear_models.py`: trains one linear regression model per gene, performs 5-fold cross-validation, computes coefficient p-values and bootstrap confidence intervals, and saves the trained models.
* `models/`: trained linear regression models for all genes, produced by running `train_linear_models.py` on the gene-specific input files.
* `requirements.txt`: packages needed to run the scripts.


## Data

The original CPTAC data are publicly available through the `cptac` Python package. Running

```bash
python download_and_preprocess_data.py

downloads the data and reproduces the preprocessing described in the manuscript. The processed data used in this study are also provided in the `data/cptac_dataframes` directory.

## Gene-specific input files

The regression models are trained on gene-specific input files provided under `data/gene_files_STRING800/`. These are the input files used for the analyses reported in the manuscript and are provided for ease of model training.

For each target gene, the corresponding input file contains:

* the transcript abundance of the target gene,
* the transcript abundances of its STRING interaction partners,
* cancer type,
* disease status (tumor or normal, derived from the CPTAC sample identifier),
* the corresponding protein abundance, used as the response variable.

Input files are provided for the 5,447 genes included in the analysis, which are listed in `data/genes_analyzed.txt`. Interaction partners were retrieved using the STRING `interaction_partners` API endpoint for human proteins (taxon 9606), with a minimum combined interaction score of 800, and were restricted to genes within this analysis set.

## Model training

The regression models can then be trained using

```bash
python train_linear_models.py \
    --data_dir data/gene_files_STRING800 \
    --model_dir models \
    --results_dir results
```

To exclude each gene's own transcript from the predictors, add the `--drop_self` flag.

For each gene, the script performs 5-fold cross-validation and reports the Pearson correlation between observed and predicted protein abundance. The model is subsequently fitted to the full dataset to obtain regression coefficients, coefficient p-values, and bootstrap confidence intervals. The fitted models are saved in the specified model directory.

## Citation

If you use these scripts, processed data, or trained models, please cite the associated manuscript.