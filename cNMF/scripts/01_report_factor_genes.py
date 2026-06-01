#!/usr/bin/env python
"""Summarize cNMF factor-gene assignment across factor numbers.

This script consolidates the report-generation code from
`C22_2.Report_Factor_Genes.ipynb`. It expects the cNMF output directory to
contain per-factor-number folders such as `result/fs50`, `result/fs100`, ...
with `program_genes.csv`, `Gene_vs_prog_spearman_corr.csv`, and optional GO
term result files.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help="cNMF batch-corrected result directory containing result/fs*/.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory where summary tables and figures will be written.",
    )
    parser.add_argument(
        "--factor-numbers",
        type=int,
        nargs="+",
        default=[50, 100, 150, 200, 250, 300, 350, 400],
        help="Factor numbers to summarize.",
    )
    parser.add_argument(
        "--example-factor-number",
        type=int,
        default=50,
        help="Factor number used for the gene-assignment distribution plot.",
    )
    return parser.parse_args()


def split_genes(value: object) -> list[str]:
    if pd.isna(value):
        return []
    return [gene for gene in str(value).split(",") if gene]


def plot_assignment_correlations(data_dir: Path, output_dir: Path, factor_number: int) -> None:
    fs_dir = data_dir / "result" / f"fs{factor_number}"
    corr_df = pd.read_csv(fs_dir / "Gene_vs_prog_spearman_corr.csv", index_col=0)
    program_genes = pd.read_csv(fs_dir / "program_genes.csv", index_col=0)

    fig, axes = plt.subplots(1, 3, figsize=(18, 5), sharey=True)
    columns = [
        ("pg_by_loadings", "Top loading genes"),
        ("pg_by_spearman", "Spearman-selected genes"),
        ("pg_by_spearman_wo_minmax", "Spearman genes without min/max"),
    ]

    for ax, (column, title) in zip(axes, columns):
        if column not in program_genes.columns:
            ax.set_axis_off()
            continue

        plot_rows: list[list[float]] = []
        for program, genes_value in zip(corr_df.columns, program_genes[column]):
            genes = [gene for gene in split_genes(genes_value) if gene in corr_df.index]
            plot_rows.append([corr_df.loc[gene, program] for gene in genes])

        plot_df = pd.DataFrame(plot_rows).T
        plot_df.columns = corr_df.columns
        plot_df_long = plot_df.melt(var_name="Program", value_name="Correlation")

        sns.boxplot(x="Program", y="Correlation", data=plot_df_long, ax=ax, fliersize=1)
        ax.set_title(title)
        ax.set_xlabel("Program")
        ax.set_ylabel("Spearman correlation")
        ax.set_xticklabels([])
        ax.set_ylim(0, 1)
        ax.axhline(0.1, linestyle="--", alpha=0.7, color="red")
        ax.grid(axis="y", linestyle="--", alpha=0.4)

    fig.suptitle(f"Gene-program correlation distributions, k={factor_number}")
    fig.tight_layout()
    fig.savefig(output_dir / f"gene_program_correlation_k{factor_number}.pdf", bbox_inches="tight")
    fig.savefig(output_dir / f"gene_program_correlation_k{factor_number}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def summarize_gene_set_size(data_dir: Path, factor_numbers: list[int]) -> pd.DataFrame:
    records = []
    gene_columns = [
        "pg_by_loadings",
        "pg_by_spearman",
        "pg_by_spearman_wo_minmax",
    ]

    for factor_number in factor_numbers:
        program_genes = pd.read_csv(data_dir / "result" / f"fs{factor_number}" / "program_genes.csv")
        record = {"factor_number": factor_number}
        for column in gene_columns:
            if column not in program_genes.columns:
                continue
            genes = set()
            for value in program_genes[column]:
                genes.update(split_genes(value))
            record[column] = len(genes)
        records.append(record)

    return pd.DataFrame.from_records(records).set_index("factor_number")


def summarize_go_terms(data_dir: Path, factor_numbers: list[int]) -> pd.DataFrame:
    records = []
    for factor_number in factor_numbers:
        for method in ["pg_by_loadings", "pg_by_spearman"]:
            go_path = data_dir / "result" / f"fs{factor_number}" / f"gene_ontology_{method}.csv"
            if not go_path.exists():
                continue
            go_terms = pd.read_csv(go_path)
            n_significant_terms = (
                go_terms.loc[go_terms["p_value"] < 0.05]
                .drop_duplicates("term_name")
                .shape[0]
            )
            records.append(
                {
                    "factor_number": factor_number,
                    "method": method,
                    "n_significant_go_terms": n_significant_terms,
                }
            )
    return pd.DataFrame.from_records(records)


def plot_factor_number_summary(
    gene_set_size: pd.DataFrame,
    go_summary: pd.DataFrame,
    output_dir: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    gene_set_size.plot(marker="o", ax=axes[0])
    axes[0].set_xlabel("Number of factors")
    axes[0].set_ylabel("Detected genes")
    axes[0].grid(True, linestyle="--", alpha=0.4)

    if not go_summary.empty:
        go_wide = go_summary.pivot(
            index="factor_number",
            columns="method",
            values="n_significant_go_terms",
        )
        go_wide.plot(marker="o", ax=axes[1])
    axes[1].set_xlabel("Number of factors")
    axes[1].set_ylabel("Detected GO terms")
    axes[1].grid(True, linestyle="--", alpha=0.4)

    fig.tight_layout()
    fig.savefig(output_dir / "factor_number_summary.pdf", bbox_inches="tight")
    fig.savefig(output_dir / "factor_number_summary.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    plot_assignment_correlations(args.data_dir, args.output_dir, args.example_factor_number)

    gene_set_size = summarize_gene_set_size(args.data_dir, args.factor_numbers)
    gene_set_size.to_csv(args.output_dir / "factor_number_gene_set_size.csv")

    go_summary = summarize_go_terms(args.data_dir, args.factor_numbers)
    if not go_summary.empty:
        go_summary.to_csv(args.output_dir / "factor_number_go_summary.csv", index=False)

    plot_factor_number_summary(gene_set_size, go_summary, args.output_dir)


if __name__ == "__main__":
    main()
