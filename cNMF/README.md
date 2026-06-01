# cNMF Analysis

This directory contains cleaned, command-line versions of the cNMF analyses used
for the SCZ Crop-seq paper figures.

## Scripts

- `scripts/01_report_factor_genes.py`: summarizes factor-gene assignment and
  factor-number sensitivity from cNMF result folders.
- `scripts/02_program_perturbation_regression.py`: tests associations between
  cNMF program scores and perturbation indicators using Wilcoxon tests and GLMs.
- `scripts/03_general_program_analysis.py`: computes overlap between cNMF
  program genes and perturbation DEGs, clusters DEG-associated programs, and
  writes general-program gene sets.
- `scripts/04_matr3_scyl1_linear_model.R`: models the effect of `Matr3`,
  `Scyl1`, and their interaction on a selected general program.
- `scripts/05_plot_general_program_umap.R`: merges general-program scores into
  a Seurat object and plots cell type/program UMAP panels.
- `scripts/06_scz_postmortem_enrichment.R`: maps mouse general-program genes to
  human orthologs and tests enrichment against SCZ postmortem DEG scores.

## Example Usage

Set these paths to the local data/result locations before running:

```bash
CNMF_DIR=/path/to/cNMF_batch_corrected
OUT_DIR=/path/to/cNMF_publication_outputs
```

Summarize factor-gene assignment:

```bash
python cNMF/scripts/01_report_factor_genes.py \
  --data-dir "$CNMF_DIR" \
  --output-dir "$OUT_DIR/factor_gene_report"
```

Test program associations with perturbations:

```bash
python cNMF/scripts/02_program_perturbation_regression.py \
  --h5mu "$CNMF_DIR/mudata/cNMF_150_0.1.h5mu" \
  --output-dir "$OUT_DIR/program_perturbation_regression"
```

Identify general programs from perturbation-associated cNMF programs:

```bash
python cNMF/scripts/03_general_program_analysis.py \
  --h5mu "$CNMF_DIR/general_program/general_program.h5mu" \
  --program-genes "$CNMF_DIR/result/fs300/program_genes.csv" \
  --deg-per-pert /path/to/deg_per_pert.csv \
  --output-dir "$OUT_DIR/general_program_analysis" \
  --program-order gp_0 gp_1 gp_3 gp_5 gp_6 gp_4 gp_2 gp_7
```

Model the `Matr3`/`Scyl1` effect on `gp_0`:

```bash
Rscript cNMF/scripts/04_matr3_scyl1_linear_model.R \
  --scores-csv "$CNMF_DIR/general_program/general_program_scores_with_tf.csv" \
  --output-dir "$OUT_DIR/matr3_scyl1_linear_model" \
  --program gp_0
```

Plot general programs on the Seurat UMAP:

```bash
Rscript cNMF/scripts/05_plot_general_program_umap.R \
  --scores-csv "$CNMF_DIR/pert_asso_program/general_program_scores.csv" \
  --seurat-rds /path/to/A05_gex_SingleR_anno_pruned_regroup.rds \
  --output-dir "$OUT_DIR/general_program_umap"
```

Test general-program gene sets against SCZ postmortem DEG scores:

```bash
Rscript cNMF/scripts/06_scz_postmortem_enrichment.R \
  --general-program-genes "$CNMF_DIR/pert_asso_program/general_program_genes.csv" \
  --ortholog-table /path/to/m2h.txt \
  --ruzicka-xlsx /path/to/science.adg5136_data_s4.xlsx \
  --output-dir "$OUT_DIR/scz_postmortem" \
  --program-order gp_0,gp_1,gp_3,gp_5,gp_6,gp_4,gp_2,gp_7
```
