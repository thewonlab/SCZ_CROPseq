#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(optparse)
  library(readxl)
  library(tidyr)
})

option_list <- list(
  make_option("--general-program-genes", type = "character",
              help = "CSV containing general program gene sets."),
  make_option("--ortholog-table", type = "character",
              help = "Mouse-to-human ortholog table."),
  make_option("--ruzicka-xlsx", type = "character",
              help = "Ruzicka SCZ postmortem Excel workbook with one sheet per cell type."),
  make_option("--output-dir", type = "character", help = "Directory for result CSV and heatmap."),
  make_option("--gene-column", type = "character", default = "genes",
              help = "Column in general-program CSV containing comma-separated mouse genes."),
  make_option("--program-column", type = "character", default = "general_program",
              help = "Column in general-program CSV containing program labels."),
  make_option("--mouse-column", type = "character", default = "musName",
              help = "Mouse gene column in ortholog table."),
  make_option("--human-column", type = "character", default = "geneName",
              help = "Human gene column in ortholog table."),
  make_option("--n-permute", type = "integer", default = 10000,
              help = "Number of permutations per program/cell type."),
  make_option("--seed", type = "integer", default = 1234, help = "Random seed."),
  make_option("--program-order", type = "character", default = "",
              help = "Optional comma-separated display order for heatmap.")
)

opt <- parse_args(OptionParser(option_list = option_list))
required_args <- c("general_program_genes", "ortholog_table", "ruzicka_xlsx", "output_dir")
missing_args <- required_args[vapply(required_args, function(x) is.null(opt[[x]]), logical(1))]
if (length(missing_args) > 0) {
  stop(paste("Missing required arguments:", paste(paste0("--", gsub("_", "-", missing_args)), collapse = ", ")), call. = FALSE)
}

split_genes <- function(x) {
  genes <- unlist(strsplit(as.character(x), ",", fixed = TRUE))
  genes <- trimws(genes)
  unique(genes[genes != "" & !is.na(genes)])
}

dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(opt$seed)

genesets <- read.csv(opt$general_program_genes, check.names = FALSE)
orthologs <- read.table(opt$ortholog_table, header = TRUE, stringsAsFactors = FALSE)

for (column in c(opt$gene_column, opt$mouse_column, opt$human_column)) {
  source_df <- if (column %in% colnames(genesets)) genesets else orthologs
  if (!column %in% colnames(source_df)) {
    stop(paste("Missing required column:", column), call. = FALSE)
  }
}

if (!opt$program_column %in% colnames(genesets)) {
  genesets[[opt$program_column]] <- paste0("Program", seq_len(nrow(genesets)) - 1)
}

ortholog_map <- orthologs[[opt$human_column]]
names(ortholog_map) <- orthologs[[opt$mouse_column]]

genesets <- genesets %>%
  mutate(
    mouse_gene_list = lapply(.data[[opt$gene_column]], split_genes),
    human_gene_list = lapply(mouse_gene_list, function(g) unique(na.omit(unname(ortholog_map[g])))),
    human_gene = vapply(human_gene_list, paste, collapse = ",", FUN.VALUE = character(1))
  )

write.csv(genesets, file.path(opt$output_dir, "general_program_genes_with_human_orthologs.csv"), row.names = FALSE)

sheets <- readxl::excel_sheets(opt$ruzicka_xlsx)
ruzicka <- lapply(sheets, function(sheet) {
  dat <- readxl::read_excel(opt$ruzicka_xlsx, sheet = sheet)
  required <- c("gene", "Meta_adj.P.Val", "Meta_logFC")
  missing <- setdiff(required, colnames(dat))
  if (length(missing) > 0) {
    stop(paste("Sheet", sheet, "is missing columns:", paste(missing, collapse = ", ")), call. = FALSE)
  }
  dat %>% mutate(degscore = -log10(Meta_adj.P.Val) * Meta_logFC)
})
names(ruzicka) <- sheets

background_genes <- unique(unlist(genesets$human_gene_list))
results <- list()
row_idx <- 1

for (program_idx in seq_len(nrow(genesets))) {
  program_label <- as.character(genesets[[opt$program_column]][program_idx])
  program_genes <- genesets$human_gene_list[[program_idx]]

  for (celltype in names(ruzicka)) {
    dat <- ruzicka[[celltype]]
    target_genes <- intersect(program_genes, dat$gene)
    background_celltype <- intersect(background_genes, dat$gene)

    if (length(target_genes) == 0 || length(background_celltype) < length(target_genes)) {
      pval <- NA_real_
      target_score <- NA_real_
      signed_log_pval <- NA_real_
    } else {
      n <- length(target_genes)
      permute_scores <- replicate(opt$n_permute, {
        random_genes <- sample(background_celltype, n)
        sum(dat$degscore[dat$gene %in% random_genes], na.rm = TRUE)
      })
      target_score <- sum(dat$degscore[dat$gene %in% target_genes], na.rm = TRUE)
      tail_count <- if (target_score < 0) {
        sum(permute_scores < target_score)
      } else {
        sum(permute_scores > target_score)
      }
      pval <- ifelse(tail_count == 0, 1 / opt$n_permute, tail_count / opt$n_permute)
      signed_log_pval <- sign(target_score) * -log(pval)
    }

    results[[row_idx]] <- data.frame(
      Program = program_label,
      celltype = celltype,
      n_target_genes = length(target_genes),
      target_score = target_score,
      pval = pval,
      signed_log_pval = signed_log_pval,
      stringsAsFactors = FALSE
    )
    row_idx <- row_idx + 1
  }
}

result_df <- bind_rows(results) %>%
  mutate(significant = pval < 0.05)
write.csv(result_df, file.path(opt$output_dir, "SCZ_postmortem.csv"), row.names = FALSE)

heatmap_df <- result_df
if (nzchar(opt$program_order)) {
  program_order <- strsplit(opt$program_order, ",")[[1]]
  heatmap_df$Program <- factor(heatmap_df$Program, levels = program_order)
}

p <- ggplot(heatmap_df, aes(x = celltype, y = Program, fill = signed_log_pval)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0, name = "Signed -log(p)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Cell type", y = "Program")

ggsave(file.path(opt$output_dir, "SCZ_postmortem_heatmap.pdf"), p, width = 8, height = 5)
ggsave(file.path(opt$output_dir, "SCZ_postmortem_heatmap.png"), p, width = 8, height = 5, dpi = 300)
