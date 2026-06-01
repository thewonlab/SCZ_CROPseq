#!/usr/bin/env python
"""Test associations between cNMF program scores and perturbations.

This script consolidates the Wilcoxon and GLM analyses from
`C11_0.cNMF_ad_hoc_Pert_Asso_with_Regression.py`.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import mudata
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from matplotlib.patches import Rectangle
from scipy.stats import ranksums
from statsmodels.stats.multitest import multipletests


DEFAULT_TF_LIST = [
    "Banf1",
    "Dpf2",
    "Eif1ad",
    "Fxr1",
    "Matr3",
    "Mef2c",
    "Nsd3",
    "Paip2",
    "Rbm26",
    "Rnaseh2c",
    "Scyl1",
    "Srebf1",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5mu", type=Path, required=True, help="Input MuData file with a cNMF modality.")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for CSV and heatmap outputs.")
    parser.add_argument("--perturbations", nargs="+", default=DEFAULT_TF_LIST, help="Perturbation indicator columns.")
    parser.add_argument(
        "--confounders",
        nargs="+",
        default=["nCount_RNA", "nCount_crispr", "nFeature_crispr", "batch_num"],
        help="Covariate columns in mdata.mod['cNMF'].obs.",
    )
    parser.add_argument(
        "--methods",
        nargs="+",
        default=["wilcoxon", "gamma", "loglinear", "inverse_gaussian"],
        choices=["wilcoxon", "gamma", "loglinear", "inverse_gaussian"],
        help="Association methods to run.",
    )
    parser.add_argument("--alpha", type=float, default=0.05, help="FDR threshold for heatmap annotations.")
    return parser.parse_args()


def load_scores(h5mu: Path) -> tuple[mudata.MuData, pd.DataFrame]:
    mdata = mudata.read_h5mu(h5mu)
    scores = pd.DataFrame(
        mdata.mod["cNMF"].X,
        index=mdata.mod["cNMF"].obs_names,
        columns=mdata.mod["cNMF"].var_names,
    )
    return mdata, scores


def adjust_pvalues(p_values: pd.DataFrame) -> pd.DataFrame:
    valid = np.isfinite(p_values.to_numpy())
    adjusted = np.full(p_values.shape, np.nan, dtype=float)
    adjusted[valid] = multipletests(p_values.to_numpy()[valid], method="fdr_bh")[1]
    return pd.DataFrame(adjusted, index=p_values.index, columns=p_values.columns)


def run_wilcoxon(scores: pd.DataFrame, obs: pd.DataFrame, perturbations: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    stat = pd.DataFrame(index=scores.columns, columns=perturbations, dtype=float)
    pval = pd.DataFrame(index=scores.columns, columns=perturbations, dtype=float)

    for perturbation in perturbations:
        indicator = obs[perturbation]
        for program in scores.columns:
            result = ranksums(scores.loc[indicator == 0, program], scores.loc[indicator == 1, program])
            stat.loc[program, perturbation] = result.statistic
            pval.loc[program, perturbation] = result.pvalue

    return stat, adjust_pvalues(pval)


def run_glm(
    scores: pd.DataFrame,
    obs: pd.DataFrame,
    perturbations: list[str],
    confounders: list[str],
    method: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    stat = pd.DataFrame(index=scores.columns, columns=perturbations, dtype=float)
    pval = pd.DataFrame(index=scores.columns, columns=perturbations, dtype=float)
    covariates = obs[confounders].copy()

    if method == "gamma":
        formula = "program_score ~ perturbation + " + " + ".join(confounders)
        family = sm.families.Gamma(link=sm.families.links.Log())
    elif method == "loglinear":
        formula = "np.log(program_score) ~ perturbation + " + " + ".join(confounders)
        family = sm.families.Gaussian()
    elif method == "inverse_gaussian":
        formula = "program_score ~ perturbation + " + " + ".join(confounders)
        family = sm.families.InverseGaussian()
    else:
        raise ValueError(f"Unsupported GLM method: {method}")

    for perturbation_name in perturbations:
        for program in scores.columns:
            model_data = covariates.copy()
            model_data["perturbation"] = obs[perturbation_name]
            model_data["program_score"] = scores[program].clip(lower=1e-6)

            try:
                fit = smf.glm(formula=formula, data=model_data, family=family).fit()
                stat.loc[program, perturbation_name] = fit.params["perturbation"]
                pval.loc[program, perturbation_name] = fit.pvalues["perturbation"]
            except Exception as exc:
                print(f"Skipping {program} vs {perturbation_name}: {exc}")

    return stat, adjust_pvalues(pval)


def plot_heatmaps(
    stat: pd.DataFrame,
    qval: pd.DataFrame,
    output_path: Path,
    title: str,
    alpha: float,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(16, max(6, 0.18 * len(stat))))

    sns.heatmap(stat, cmap="coolwarm", center=0, linewidths=0.4, ax=axes[0])
    axes[0].set_title(f"{title}: statistic/coefficient")
    axes[0].set_xlabel("Perturbation")
    axes[0].set_ylabel("Program")

    sns.heatmap(qval, cmap="Blues_r", vmin=0, vmax=alpha, linewidths=0.4, ax=axes[1])
    axes[1].set_title(f"{title}: FDR")
    axes[1].set_xlabel("Perturbation")
    axes[1].set_ylabel("Program")

    for ax in axes:
        for row in range(qval.shape[0]):
            for col in range(qval.shape[1]):
                if pd.notna(qval.iloc[row, col]) and qval.iloc[row, col] < alpha:
                    ax.add_patch(Rectangle((col, row), 1, 1, fill=False, edgecolor="yellow", lw=1.5))

    fig.tight_layout()
    fig.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    mdata, scores = load_scores(args.h5mu)
    obs = mdata.mod["cNMF"].obs
    missing_columns = [col for col in args.perturbations + args.confounders if col not in obs.columns]
    if missing_columns:
        raise ValueError(f"Missing columns in cNMF obs: {missing_columns}")

    for method in args.methods:
        if method == "wilcoxon":
            stat, qval = run_wilcoxon(scores, obs, args.perturbations)
        else:
            stat, qval = run_glm(scores, obs, args.perturbations, args.confounders, method)

        stat.to_csv(args.output_dir / f"{method}_statistic.csv")
        qval.to_csv(args.output_dir / f"{method}_fdr.csv")
        plot_heatmaps(stat, qval, args.output_dir / f"{method}_heatmap", method, args.alpha)


if __name__ == "__main__":
    main()
