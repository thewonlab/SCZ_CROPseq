#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(optparse)
  library(tidyr)
})

option_list <- list(
  make_option("--scores-csv", type = "character", help = "CSV containing general program scores and perturbation metadata."),
  make_option("--output-dir", type = "character", help = "Directory for model summaries and figures."),
  make_option("--program", type = "character", default = "gp_0", help = "General program score column to model."),
  make_option("--cell-types", type = "character", default = "Astro,GABAergic,Glutamatergic",
              help = "Comma-separated cell types to include."),
  make_option("--cell-type-column", type = "character", default = "SingleR_anno_class",
              help = "Column containing cell type labels.")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$scores_csv) || is.null(opt$output_dir)) {
  stop("--scores-csv and --output-dir are required", call. = FALSE)
}

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
cell_types <- strsplit(opt$cell_types, ",")[[1]]

scores <- read.csv(opt$scores_csv, check.names = FALSE)
required_columns <- c(opt$program, "Matr3", "Scyl1", opt$cell_type_column)
missing_columns <- setdiff(required_columns, colnames(scores))
if (length(missing_columns) > 0) {
  stop(paste("Missing required columns:", paste(missing_columns, collapse = ", ")), call. = FALSE)
}

model_data <- scores %>%
  mutate(
    case = case_when(
      Matr3 == 0 & Scyl1 == 0 ~ "No",
      Matr3 == 1 & (Scyl1 == 0 | is.na(Scyl1)) ~ "Matr3",
      (Matr3 == 0 | is.na(Matr3)) & Scyl1 == 1 ~ "Scyl1",
      Matr3 == 1 & Scyl1 == 1 ~ "Both",
      TRUE ~ NA_character_
    ),
    case = factor(case, levels = c("No", "Matr3", "Scyl1", "Both")),
    !!opt$cell_type_column := relevel(factor(.data[[opt$cell_type_column]]), ref = cell_types[1])
  ) %>%
  filter(.data[[opt$cell_type_column]] %in% cell_types) %>%
  drop_na(all_of(required_columns), case)

formula_by_cell_type <- as.formula(paste0("`", opt$program, "` ~ case * `", opt$cell_type_column, "`"))
fit_by_cell_type <- lm(formula_by_cell_type, data = model_data)
capture.output(summary(fit_by_cell_type), file = file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1_by_cell_type_lm.txt")))

new_by_cell_type <- expand.grid(
  case = factor(c("No", "Matr3", "Scyl1", "Both"), levels = c("No", "Matr3", "Scyl1", "Both")),
  cell_type = factor(cell_types, levels = cell_types)
)
colnames(new_by_cell_type)[colnames(new_by_cell_type) == "cell_type"] <- opt$cell_type_column

pred_by_cell_type <- as.data.frame(
  predict(fit_by_cell_type, newdata = new_by_cell_type, interval = "confidence", level = 0.95)
)
plot_by_cell_type <- bind_cols(new_by_cell_type, pred_by_cell_type)

p1 <- ggplot(plot_by_cell_type, aes(x = case, y = fit, fill = .data[[opt$cell_type_column]])) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.8), width = 0.2) +
  facet_wrap(as.formula(paste("~", opt$cell_type_column))) +
  labs(x = "Perturbation case", y = paste("Predicted", opt$program), fill = "Cell type") +
  theme_minimal(base_size = 12)

ggsave(file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1_by_cell_type.pdf")), p1, width = 8, height = 4.5)
ggsave(file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1_by_cell_type.png")), p1, width = 8, height = 4.5, dpi = 300)

formula_without_cell_type <- as.formula(paste0("`", opt$program, "` ~ Matr3 * Scyl1"))
fit_without_cell_type <- lm(formula_without_cell_type, data = model_data)
capture.output(summary(fit_without_cell_type), file = file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1_lm.txt")))

new_without_cell_type <- data.frame(
  Matr3 = c(0, 1, 0, 1),
  Scyl1 = c(0, 0, 1, 1),
  case = factor(c("No", "Matr3", "Scyl1", "Both"), levels = c("No", "Matr3", "Scyl1", "Both"))
)
pred_without_cell_type <- as.data.frame(
  predict(fit_without_cell_type, newdata = new_without_cell_type, interval = "confidence", level = 0.95)
)
plot_without_cell_type <- bind_cols(new_without_cell_type, pred_without_cell_type)

p2 <- ggplot(plot_without_cell_type, aes(x = case, y = fit, fill = case)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = lwr, ymax = upr), width = 0.2) +
  labs(x = "Perturbation case", y = paste("Predicted", opt$program)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

ggsave(file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1.pdf")), p2, width = 5, height = 4)
ggsave(file.path(opt$output_dir, paste0(opt$program, "_matr3_scyl1.png")), p2, width = 5, height = 4, dpi = 300)
