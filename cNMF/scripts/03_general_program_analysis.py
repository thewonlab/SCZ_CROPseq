#!/usr/bin/env python
"""Identify perturbation-associated cNMF programs and cluster them.

This script consolidates the core analyses from
`C22_3.cNMF_ad_hoc_pert_GP_analysis.ipynb`: program/DEG overlap testing,
selection of DEG-associated programs, hierarchical clustering by gene-set
Jaccard distance, and general-program summary outputs.
"""

from __future__ import annotations

import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path

import matplotlib.pyplot as plt
import mudata
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import cut_tree, dendrogram, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import fisher_exact
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5mu", type=Path, required=True, help="Input MuData file with rna/cNMF/general_program modalities.")
    parser.add_argument("--program-genes", type=Path, required=True, help="CSV with cNMF program gene sets.")
    parser.add_argument("--deg-per-pert", type=Path, required=True, help="CSV with perturbation DEG genes in column `testgene`.")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for analysis outputs.")
    parser.add_argument("--gene-column", default="pg_by_spearman", help="Column in program-genes CSV containing comma-separated genes.")
    parser.add_argument("--n-clusters", type=int, default=8, help="Number of general programs to derive.")
    parser.add_argument("--alpha", type=float, default=0.05, help="FDR threshold for perturbation-associated programs.")
    parser.add_argument("--deg-clusters-json", type=Path, default=None, help="Optional DEG cluster JSON for program-overlap summary.")
    parser.add_argument("--program-order", nargs="+", default=None, help="Optional display order, e.g. gp_0 gp_1 gp_3 ...")
    return parser.parse_args()


def split_genes(value: object) -> list[str]:
    if pd.isna(value):
        return []
    if isinstance(value, list):
        return value
    return [gene for gene in str(value).split(",") if gene]


def jaccard(set_a: set[str], set_b: set[str]) -> float:
    union = set_a | set_b
    return len(set_a & set_b) / len(union) if union else 0.0


def load_inputs(program_genes_path: Path, deg_per_pert_path: Path, gene_column: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    program_genes = pd.read_csv(program_genes_path, index_col=0)
    program_genes[gene_column] = program_genes[gene_column].apply(split_genes)

    pert_meta = pd.read_csv(deg_per_pert_path, index_col=0)
    pert_meta["testgene"] = pert_meta["testgene"].apply(split_genes)
    return program_genes, pert_meta


def test_program_deg_overlap(
    program_genes: pd.DataFrame,
    pert_meta: pd.DataFrame,
    gene_column: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    gene_universe = set().union(*program_genes[gene_column], *pert_meta["testgene"])
    jaccard_mat = pd.DataFrame(index=program_genes.index, columns=pert_meta.index, dtype=float)
    pval_mat = pd.DataFrame(index=program_genes.index, columns=pert_meta.index, dtype=float)

    for program_name, program_gene_list in program_genes[gene_column].items():
        program_set = set(program_gene_list)
        for perturbation_name, pert_gene_list in pert_meta["testgene"].items():
            pert_set = set(pert_gene_list)
            jaccard_mat.loc[program_name, perturbation_name] = jaccard(program_set, pert_set)

            overlap = len(program_set & pert_set)
            only_program = len(program_set - pert_set)
            only_pert = len(pert_set - program_set)
            neither = len(gene_universe - program_set - pert_set)
            _, pval = fisher_exact([[overlap, only_program], [only_pert, neither]], alternative="greater")
            pval_mat.loc[program_name, perturbation_name] = pval

    qvals = multipletests(pval_mat.to_numpy().ravel(), method="fdr_bh")[1].reshape(pval_mat.shape)
    qval_mat = pd.DataFrame(qvals, index=pval_mat.index, columns=pval_mat.columns)
    return jaccard_mat, pval_mat, qval_mat


def plot_program_deg_heatmap(qval_mat: pd.DataFrame, output_dir: Path) -> None:
    neglogq = -np.log10(qval_mat.clip(lower=np.finfo(float).tiny))
    neglogq = neglogq.clip(upper=10)
    significant = (qval_mat < 0.05).sum(axis=1) > 0
    col_colors = pd.DataFrame(
        significant.map({True: "#B22222", False: "#D3D3D3"}).to_numpy().reshape(1, -1),
        columns=qval_mat.index,
        index=["significant"],
    )

    grid = sns.clustermap(
        neglogq.T,
        cmap="Reds",
        figsize=(10, 7),
        metric="euclidean",
        method="average",
        col_colors=col_colors.T,
    )
    grid.fig.suptitle("Program vs perturbation DEG overlap (-log10 FDR)", y=1.02)
    grid.savefig(output_dir / "program_vs_deg_fisher_neglog10_fdr.pdf", bbox_inches="tight")
    grid.savefig(output_dir / "program_vs_deg_fisher_neglog10_fdr.png", dpi=300, bbox_inches="tight")
    plt.close(grid.fig)


def cluster_programs(program_genes: pd.DataFrame, selected_programs: pd.Index, gene_column: str, n_clusters: int) -> pd.Series:
    selected = program_genes.loc[selected_programs]
    similarity = pd.DataFrame(0.0, index=selected.index, columns=selected.index)

    for name_a, name_b in combinations_with_replacement(selected.index, 2):
        score = jaccard(set(selected.loc[name_a, gene_column]), set(selected.loc[name_b, gene_column]))
        similarity.loc[name_a, name_b] = score
        similarity.loc[name_b, name_a] = score
    np.fill_diagonal(similarity.values, 1.0)

    distance = 1 - similarity
    condensed = squareform(distance.to_numpy(), checks=False)
    linkage_matrix = linkage(condensed, method="ward")
    labels = cut_tree(linkage_matrix, n_clusters=n_clusters).flatten()

    cluster_series = pd.Series(labels, index=selected.index, name="general_program")
    return cluster_series


def plot_cluster_dendrogram_and_tsne(cluster_series: pd.Series, program_genes: pd.DataFrame, gene_column: str, output_dir: Path) -> None:
    selected = program_genes.loc[cluster_series.index]
    similarity = pd.DataFrame(0.0, index=selected.index, columns=selected.index)
    for name_a, name_b in combinations_with_replacement(selected.index, 2):
        score = jaccard(set(selected.loc[name_a, gene_column]), set(selected.loc[name_b, gene_column]))
        similarity.loc[name_a, name_b] = score
        similarity.loc[name_b, name_a] = score
    np.fill_diagonal(similarity.values, 1.0)

    distance = 1 - similarity
    linkage_matrix = linkage(squareform(distance.to_numpy(), checks=False), method="ward")
    ordered_labels = [distance.index[i] for i in leaves_list(linkage_matrix)]

    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    dendrogram(linkage_matrix, labels=ordered_labels, no_labels=True, ax=axes[0])
    axes[0].set_title("Hierarchical clustering")
    axes[0].set_ylabel("Distance")

    perplexity = min(30, max(2, len(distance) // 5))
    coords = TSNE(
        n_components=2,
        metric="precomputed",
        perplexity=perplexity,
        init="random",
        learning_rate="auto",
        random_state=0,
    ).fit_transform(distance.to_numpy())
    tsne_df = pd.DataFrame(coords, index=distance.index, columns=["tSNE_1", "tSNE_2"])
    tsne_df["cluster"] = cluster_series.astype(str)
    sns.scatterplot(data=tsne_df, x="tSNE_1", y="tSNE_2", hue="cluster", s=30, ax=axes[1])
    axes[1].set_title("Program gene-set t-SNE")
    axes[1].legend(title="Cluster", bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    fig.savefig(output_dir / "perturbation_associated_program_clusters.pdf", bbox_inches="tight")
    fig.savefig(output_dir / "perturbation_associated_program_clusters.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_general_program_genes(
    program_genes: pd.DataFrame,
    cluster_series: pd.Series,
    gene_column: str,
    output_dir: Path,
) -> pd.DataFrame:
    annotated = program_genes.copy()
    annotated["general_program"] = cluster_series.reindex(annotated.index, fill_value=999)
    records = []

    for cluster_id, cluster_df in annotated.groupby("general_program"):
        genes = sorted(set().union(*cluster_df[gene_column]))
        records.append(
            {
                "general_program": f"gp_{cluster_id}" if cluster_id != 999 else "not_deg_associated",
                "n_subprograms": cluster_df.shape[0],
                "subprograms": ",".join(map(str, cluster_df.index)),
                "n_genes": len(genes),
                "genes": ",".join(genes),
            }
        )

    general_program_genes = pd.DataFrame.from_records(records)
    annotated.to_csv(output_dir / "program_genes_with_general_program.csv")
    general_program_genes.to_csv(output_dir / "general_program_genes.csv", index=False)
    return general_program_genes


def plot_mean_program_scores(mdata: mudata.MuData, output_dir: Path, program_order: list[str] | None) -> None:
    if "general_program" not in mdata.mod or "SingleR_anno_class" not in mdata.mod["cNMF"].obs:
        return

    gp_scores = pd.DataFrame(
        mdata.mod["general_program"].X,
        index=mdata.mod["general_program"].obs_names,
        columns=mdata.mod["general_program"].var_names,
    )
    if program_order is not None:
        gp_scores = gp_scores[[program for program in program_order if program in gp_scores.columns]]

    scaled = pd.DataFrame(
        StandardScaler().fit_transform(gp_scores),
        index=gp_scores.index,
        columns=gp_scores.columns,
    )
    scaled["cell_type"] = mdata.mod["cNMF"].obs.loc[scaled.index, "SingleR_anno_class"]
    mean_scores = scaled.groupby("cell_type").mean()

    fig, ax = plt.subplots(figsize=(7, 5))
    sns.heatmap(mean_scores.T, cmap=sns.diverging_palette(0, 120, as_cmap=True), center=0, ax=ax)
    ax.set_xlabel("Cell type")
    ax.set_ylabel("General program")
    fig.tight_layout()
    fig.savefig(output_dir / "general_program_mean_scores_by_cell_type.pdf", bbox_inches="tight")
    fig.savefig(output_dir / "general_program_mean_scores_by_cell_type.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_deg_cluster_overlap(general_program_genes: pd.DataFrame, deg_clusters_json: Path, output_dir: Path) -> None:
    with deg_clusters_json.open() as handle:
        deg_clusters = json.load(handle)

    rows = []
    for _, gp_row in general_program_genes.iterrows():
        gp_genes = set(split_genes(gp_row["genes"]))
        for cluster_name, cluster_genes in deg_clusters.items():
            rows.append(
                {
                    "general_program": gp_row["general_program"],
                    "deg_cluster": cluster_name,
                    "jaccard": jaccard(gp_genes, set(cluster_genes)),
                }
            )
    overlap = pd.DataFrame.from_records(rows)
    overlap.to_csv(output_dir / "general_program_vs_deg_cluster_jaccard.csv", index=False)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    program_genes, pert_meta = load_inputs(args.program_genes, args.deg_per_pert, args.gene_column)
    jaccard_mat, pval_mat, qval_mat = test_program_deg_overlap(program_genes, pert_meta, args.gene_column)
    jaccard_mat.to_csv(args.output_dir / "program_vs_perturbation_deg_jaccard.csv")
    pval_mat.to_csv(args.output_dir / "program_vs_perturbation_deg_pvalue.csv")
    qval_mat.to_csv(args.output_dir / "program_vs_perturbation_deg_fdr.csv")
    plot_program_deg_heatmap(qval_mat, args.output_dir)

    selected_programs = qval_mat.index[(qval_mat < args.alpha).sum(axis=1) > 0]
    if len(selected_programs) < args.n_clusters:
        raise ValueError(
            f"Only {len(selected_programs)} programs pass FDR < {args.alpha}; "
            f"cannot form {args.n_clusters} clusters."
        )

    cluster_series = cluster_programs(program_genes, selected_programs, args.gene_column, args.n_clusters)
    cluster_series.to_csv(args.output_dir / "perturbation_associated_program_clusters.csv")
    plot_cluster_dendrogram_and_tsne(cluster_series, program_genes, args.gene_column, args.output_dir)

    general_program_genes = write_general_program_genes(program_genes, cluster_series, args.gene_column, args.output_dir)
    mdata = mudata.read_h5mu(args.h5mu)
    plot_mean_program_scores(mdata, args.output_dir, args.program_order)

    if args.deg_clusters_json is not None:
        write_deg_cluster_overlap(general_program_genes, args.deg_clusters_json, args.output_dir)


if __name__ == "__main__":
    main()
