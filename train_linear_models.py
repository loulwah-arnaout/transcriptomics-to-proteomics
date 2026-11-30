import os
import argparse
import numpy as np
import pandas as pd
from joblib import dump
from scipy import stats
from scipy.stats import pearsonr
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import cross_val_predict
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.pipeline import make_pipeline

def load_gene_data(gene_name, data_dir):
    """
    Load gene expression data for a specific gene, one-hot encode categorical variables, 
    and drop features with all NaN values.

    Returns:
        data: pd.DataFrame of the loaded data
    """
    file_path = os.path.join(data_dir, f"{gene_name}.tsv")
    data = pd.read_csv(file_path, sep='\t', index_col=0)

    data = data.drop(columns=["sex", "age"], errors="ignore")

    categorical_cols = ["type", "disease_status"]

    encoder = OneHotEncoder(sparse_output=False, handle_unknown="ignore")
    encoded = encoder.fit_transform(data[categorical_cols])
    encoded_df = pd.DataFrame(encoded, columns=encoder.get_feature_names_out(categorical_cols), index=data.index)
    data = data.drop(columns=categorical_cols).join(encoded_df)

    data = data.dropna(axis=1, how="all")

    return data

def compute_pvalues_from_pipeline(pipeline, X, y):
    """
    Compute two-sided t-test p-values for coefficients in an OLS model,
    matching sklearn Pipeline(StandardScaler, LinearRegression).

    Returns:
        pvals: np.array of length (1 + n_features)
               [intercept_pval, pval_feature1, ..., pval_featureN]
    """
    scaler = pipeline.named_steps["standardscaler"]
    lr = pipeline.named_steps["linearregression"]

    X_scaled = scaler.transform(X)  # (n, p)
    # add intercept column
    n = X_scaled.shape[0]
    X_design = np.column_stack([np.ones(n), X_scaled])  # (n, p+1)

    beta = np.concatenate([[lr.intercept_], lr.coef_])  # (p+1,)
    residuals = y.values - pipeline.predict(X)

    df = n - X_design.shape[1]
    if df <= 0:
        # not enough samples to estimate variance
        return np.full(X_design.shape[1], np.nan)

    mse = np.sum(residuals ** 2) / df
    xtx_inv = np.linalg.pinv(X_design.T @ X_design)
    se = np.sqrt(np.diag(mse * xtx_inv))

    with np.errstate(divide="ignore", invalid="ignore"):
        t_stats = beta / se

    pvals = 2 * (1 - stats.t.cdf(np.abs(t_stats), df))
    return pvals

def compute_bootstrap_ci(X, y, n_bootstrap=1000, alpha=0.05, random_state=42):
    """
    Compute bootstrap confidence intervals for linear regression coefficients.
    """
    rng = np.random.default_rng(random_state)
    n_samples = X.shape[0]
    boot_coefs = []

    for _ in range(n_bootstrap):
        sample_idx = rng.choice(n_samples, size=n_samples, replace=True)

        model = make_pipeline(StandardScaler(), LinearRegression())
        model.fit(X.iloc[sample_idx], y.iloc[sample_idx])

        boot_coefs.append(model.named_steps["linearregression"].coef_)

    boot_coefs = np.asarray(boot_coefs)

    ci_low = np.percentile(boot_coefs, 100 * alpha / 2, axis=0)
    ci_high = np.percentile(boot_coefs, 100 * (1 - alpha / 2), axis=0)

    return ci_low, ci_high

def train_gene_model(data, gene_name, n_splits, n_bootstrap, bootstrap_alpha, drop_self):
    y = data["prot_abundance"]
    X = data.drop(columns=["prot_abundance"])

    if drop_self:
        X = X.iloc[:, 1:]

    if X.shape[1] == 0:
        print(f"Skipping {gene_name}: no features left after dropping metadata and self transcript.")
        return None, None

    model = make_pipeline(StandardScaler(), LinearRegression())

    y_pred = cross_val_predict(model, X, y, cv=n_splits, n_jobs=5)
    pearson_corr = pearsonr(y, y_pred)[0]

    model.fit(X, y)
    lr = model.named_steps["linearregression"]

    
    pvals = compute_pvalues_from_pipeline(model, X, y)
    ci_low, ci_high = compute_bootstrap_ci(
        X, y,
        n_bootstrap=n_bootstrap,
        alpha=bootstrap_alpha,
        random_state=42
    )

    result = {
        "gene_name": gene_name,
        "n_features": X.shape[1],
        "pearson_corr": pearson_corr,
        "intercept": lr.intercept_,
        "intercept_pval": pvals[0],
    }

    for feature, coef, pval, low, high in zip(X.columns, lr.coef_, pvals[1:], ci_low, ci_high):
        result[feature] = coef
        result[f"{feature}_pval"] = pval
        result[f"{feature}_boot_ci_low"] = low
        result[f"{feature}_boot_ci_high"] = high
        result[f"{feature}_boot_sign_stable"] = (low > 0) or (high < 0)

    return result, model

def main():
    parser = argparse.ArgumentParser(description="Train one linear regression model per gene using transcriptomic predictors.")
    parser.add_argument("--data_dir", required=True, help="Directory containing gene-specific TSV files.")
    parser.add_argument("--model_dir", required=True, help="Directory where trained joblib models are saved.")
    parser.add_argument("--results_dir", required=True, help="Directory where result tables are saved.")
    parser.add_argument("--n_splits", type=int, default=5, help="Number of cross-validation folds (default: 5)")
    parser.add_argument("--n_bootstrap", type=int, default=1000, help="Number of bootstrap resamples (default: 1000)")
    parser.add_argument("--bootstrap_alpha", type=float, default=0.05, help=" Significance level for bootstrap confidence intervals (default: 0.05)")
    parser.add_argument("--drop_self", action="store_true", help="Remove the self-transcript predictor from the model.")
    args = parser.parse_args()

    os.makedirs(args.model_dir, exist_ok=True)
    os.makedirs(args.results_dir, exist_ok=True)

    gene_files = sorted(f for f in os.listdir(args.data_dir) if f.endswith(".tsv"))
    results = []
    pearson_results = []

    for i, filename in enumerate(gene_files, start=1):
        gene_name = filename.replace(".tsv", "")
        model_path = os.path.join(args.model_dir, f"{gene_name}.joblib")

        if os.path.exists(model_path):
            print(f"Skipping {gene_name}: model already exists.")
            continue

        print(f"Processing gene {i}/{len(gene_files)}: {gene_name}")
        data = load_gene_data(gene_name, args.data_dir)
        result, model = train_gene_model(data, gene_name, args.n_splits, args.n_bootstrap, args.bootstrap_alpha, args.drop_self)
        if result is None:
            continue

        results.append(result)
        pearson_results.append({"gene_name": gene_name, "pearson_corr": result["pearson_corr"]})
        dump(model, model_path)

    pd.DataFrame(results).to_csv(
        os.path.join(args.results_dir, "evaluation_results.tsv"),
        sep="\t",
        index=False,
    )

    pd.DataFrame(pearson_results).to_csv(
        os.path.join(args.results_dir, "pearson_results.tsv"),
        sep="\t",
        index=False,
    )

    print("Done")

if __name__ == "__main__":
    main()