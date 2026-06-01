#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
  library(optparse)
  library(Seurat)
  library(tidyr)
})

option_list <- list(
  make_option("--scores-csv", type = "character", help = "CSV containing cell-level general program scores."),
  make_option("--seurat-rds", type = "character", help = "Seurat RDS with UMAP embeddings and metadata."),
  make_option("--output-dir", type = "character", help = "Directory for UMAP figures."),
  make_option("--programs", type = "character", default = paste0("gp_", 0:7, collapse = ","),
              help = "Comma-separated program score columns to plot."),
  make_option("--cell-id-column", type = "character", default = "X",
              help = "Column in scores CSV containing cell IDs. If absent, row names are used."),
  make_option("--cell-type-column", type = "character", default = "SingleR_anno_class",
              help = "Seurat metadata column used for the cell-type panel."),
  make_option("--reduction", type = "character", default = "umap.rpca",
              help = "Seurat reduction containing UMAP coordinates."),
  make_option("--score-limit", type = "double", default = 0.07,
              help = "Upper color-scale limit for program score panels."),
  make_option("--point-size", type = "double", default = 0.2,
              help = "Point size for UMAP panels.")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$scores_csv) || is.null(opt$seurat_rds) || is.null(opt$output_dir)) {
  stop("--scores-csv, --seurat-rds, and --output-dir are required", call. = FALSE)
}

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
programs <- strsplit(opt$programs, ",")[[1]]

gp_scores <- read.csv(opt$scores_csv, check.names = FALSE)
seurat_obj <- readRDS(opt$seurat_rds)

if (opt$cell_id_column %in% colnames(gp_scores)) {
  rownames(gp_scores) <- gp_scores[[opt$cell_id_column]]
  gp_scores[[opt$cell_id_column]] <- NULL
}

missing_programs <- setdiff(programs, colnames(gp_scores))
if (length(missing_programs) > 0) {
  stop(paste("Missing program columns:", paste(missing_programs, collapse = ", ")), call. = FALSE)
}
if (!opt$cell_type_column %in% colnames(seurat_obj@meta.data)) {
  stop(paste("Missing Seurat metadata column:", opt$cell_type_column), call. = FALSE)
}
if (!opt$reduction %in% names(seurat_obj@reductions)) {
  stop(paste("Missing Seurat reduction:", opt$reduction), call. = FALSE)
}

common_cells <- base::intersect(rownames(seurat_obj@meta.data), rownames(gp_scores))
if (length(common_cells) == 0) {
  stop("No overlapping cell IDs between scores CSV and Seurat metadata.", call. = FALSE)
}

seurat_obj@meta.data[common_cells, programs] <- gp_scores[common_cells, programs, drop = FALSE]

embedding <- as.data.frame(seurat_obj@reductions[[opt$reduction]]@cell.embeddings)
common_cells <- Reduce(base::intersect, list(rownames(seurat_obj@meta.data), rownames(embedding), common_cells))
embedding <- embedding[common_cells, 1:2, drop = FALSE]
colnames(embedding) <- c("UMAP_1", "UMAP_2")

plot_data <- bind_cols(
  data.frame(cell_id = common_cells, embedding, check.names = FALSE),
  seurat_obj@meta.data[common_cells, c(programs, opt$cell_type_column), drop = FALSE]
)

program_long <- plot_data %>%
  select(cell_id, UMAP_1, UMAP_2, all_of(programs)) %>%
  pivot_longer(cols = all_of(programs), names_to = "Program", values_to = "Score")

celltype_long <- plot_data %>%
  transmute(
    cell_id = cell_id,
    UMAP_1 = UMAP_1,
    UMAP_2 = UMAP_2,
    Program = "celltype",
    Score = as.character(.data[[opt$cell_type_column]])
  )

make_celltype_plot <- function(df) {
  ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = Score)) +
    geom_point(size = opt$point_size, alpha = 0.8) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    ) +
    labs(x = "", y = "", color = opt$cell_type_column)
}

make_program_plot <- function(df) {
  ggplot(df, aes(x = UMAP_1, y = UMAP_2, color = Score)) +
    geom_point(size = opt$point_size, alpha = 0.8) +
    scale_color_viridis_c(option = "plasma", limits = c(0, opt$score_limit)) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    ) +
    labs(x = "", y = "", color = "Score")
}

plot_list <- list(make_celltype_plot(celltype_long))
names(plot_list) <- "celltype"
for (program in programs) {
  plot_df <- program_long %>% filter(Program == program) %>% mutate(Score = as.numeric(Score))
  plot_list[[program]] <- make_program_plot(plot_df)
}

combined_pdf <- file.path(opt$output_dir, "umap_celltype_and_general_programs.pdf")
combined_png <- file.path(opt$output_dir, "umap_celltype_and_general_programs.png")
pdf(combined_pdf, width = 12, height = 14)
grid.arrange(grobs = plot_list, nrow = ceiling(length(plot_list) / 3), ncol = 3)
dev.off()
png(combined_png, width = 12, height = 14, units = "in", res = 300)
grid.arrange(grobs = plot_list, nrow = ceiling(length(plot_list) / 3), ncol = 3)
dev.off()

for (panel_name in names(plot_list)) {
  ggsave(
    filename = file.path(opt$output_dir, paste0("umap_", panel_name, ".png")),
    plot = plot_list[[panel_name]],
    width = 4,
    height = 4,
    dpi = 300
  )
}

set.seed(1234)
legend_cells <- sample(seq_len(nrow(celltype_long)), min(10000, nrow(celltype_long)))
ggsave(
  filename = file.path(opt$output_dir, "umap_celltype_legend.pdf"),
  plot = make_celltype_plot(celltype_long[legend_cells, ]) +
    theme(legend.position = "bottom"),
  width = 6,
  height = 5
)

first_program <- programs[1]
legend_df <- program_long %>%
  filter(Program == first_program) %>%
  mutate(Score = as.numeric(Score))
legend_rows <- sample(seq_len(nrow(legend_df)), min(10000, nrow(legend_df)))
ggsave(
  filename = file.path(opt$output_dir, "umap_program_score_legend.pdf"),
  plot = make_program_plot(legend_df[legend_rows, ]) +
    guides(color = guide_colorbar(barwidth = 10, barheight = 1.0)) +
    theme(legend.position = "bottom"),
  width = 6,
  height = 5
)
