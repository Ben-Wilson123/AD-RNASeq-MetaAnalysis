library(DESeq2)

# Load in accessions

studies <- c(
  "GSE125583",
  "GSE159699",
  "GSE163877",
  "GSE261817",
  "GSE313307",
  "GSE53697"
)

designs <- list(
  GSE125583 = ~ condition,
  GSE159699 = ~ condition + age_years,
  GSE163877 = ~ condition,
  GSE261817 = ~ condition + sex,
  GSE313307 = ~ condition + age_years + sex +
    infection + sequencing_plate,
  GSE53697 = ~ condition
)

alpha <- 0.05

output_dir <- "DESeq2_results"
dir.create(output_dir, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load counts and metadata
# ------------------------------------------------------------

data <- setNames(lapply(studies, function(study) {
  
  folder <- file.path("DESeq2_inputs", study)
  
  counts_df <- read.delim(
    gzfile(file.path(folder, "counts.tsv.gz")),
    check.names = FALSE
  )
  
  metadata <- read.delim(
    file.path(folder, "metadata.tsv"),
    check.names = FALSE
  )
  
  counts <- as.matrix(counts_df[, -1])
  rownames(counts) <- counts_df$gene_id
  
  storage.mode(counts) <- "integer"
  rownames(metadata) <- metadata$sample_id
  
  stopifnot(
    identical(colnames(counts), rownames(metadata)),
    !anyDuplicated(rownames(counts)),
    !anyDuplicated(rownames(metadata)),
    all(is.finite(counts)),
    all(counts >= 0)
  )
  
  list(
    counts = counts,
    metadata = metadata
  )
  
}), studies)

# ------------------------------------------------------------
# 3. Construct DESeq2 datasets
# ------------------------------------------------------------

dds <- setNames(lapply(studies, function(study) {
  
  counts <- data[[study]]$counts
  md <- data[[study]]$metadata
  
  md$condition <- factor(
    trimws(as.character(md$condition)),
    levels = c("Control", "AD")
  )
  
  if (anyNA(md$condition)) {
    stop(study, ": missing or unrecognized diagnosis.")
  }
  
  if ("sex" %in% names(md)) {
    md$sex <- trimws(as.character(md$sex))
    md$sex[md$sex == ""] <- NA
    md$sex <- factor(md$sex)
  }
  
  for (v in c(
    "infection",
    "sequencing_plate",
    "batch",
    "extraction_batch"
  )) {
    if (v %in% names(md)) {
      md[[v]] <- factor(md[[v]])
    }
  }
  
  dds_obj <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = md,
    design = designs[[study]]
  )
  
  # Remove genes with zero counts in every sample
  dds_obj <- dds_obj[rowSums(counts(dds_obj)) > 0, ]
  
  # Verify model matrix
  model <- model.matrix(
    designs[[study]],
    data = as.data.frame(colData(dds_obj))
  )
  
  if (qr(model)$rank != ncol(model)) {
    stop(study, ": design matrix is not full rank.")
  }
  
  dds_obj
  
}), studies)

# ------------------------------------------------------------
# 4. Fit DESeq2 models
# ------------------------------------------------------------

dds_fitted <- setNames(lapply(studies, function(study) {
  
  cat("\nFitting:", study, "\n")
  
  DESeq(dds[[study]])
  
}), studies)

# ------------------------------------------------------------
# 5. Extract AD vs Control results
# ------------------------------------------------------------

results_list <- setNames(lapply(studies, function(study) {
  
  results(
    dds_fitted[[study]],
    contrast = c("condition", "AD", "Control"),
    alpha = alpha
  )
  
}), studies)

# ------------------------------------------------------------
# 6. Export per-study findings
# ------------------------------------------------------------

all_results <- list()
summary_list <- list()

for (study in studies) {
  
  cat("\nExporting:", study, "\n")
  
  study_dir <- file.path(output_dir, study)
  dir.create(study_dir, showWarnings = FALSE)
  
  dds_obj <- dds_fitted[[study]]
  res <- results_list[[study]]
  
  # Differential-expression results
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  
  res_df <- res_df[, c(
    "gene_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )]
  
  res_df$Study <- study
  
  res_df <- res_df[, c(
    "Study",
    "gene_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )]
  
  write.table(
    res_df,
    file.path(study_dir, "differential_expression.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
  
  all_results[[study]] <- res_df
  
  # Normalized counts
  normalized <- counts(
    dds_obj,
    normalized = TRUE
  )
  
  write.table(
    data.frame(
      gene_id = rownames(normalized),
      normalized,
      check.names = FALSE
    ),
    file.path(study_dir, "normalized_counts.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Variance-stabilized expression
  vst_obj <- varianceStabilizingTransformation(
    dds_obj,
    blind = FALSE
  )
  
  vst_matrix <- assay(vst_obj)
  
  write.table(
    data.frame(
      gene_id = rownames(vst_matrix),
      vst_matrix,
      check.names = FALSE
    ),
    file.path(study_dir, "vst_expression.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Sample metadata and normalization factors
  sample_info <- as.data.frame(colData(dds_obj))
  sample_info$sample_id <- rownames(sample_info)
  sample_info$size_factor <- sizeFactors(dds_obj)
  
  write.table(
    sample_info,
    file.path(study_dir, "sample_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
  
  # Study summary
  summary_list[[study]] <- data.frame(
    Study = study,
    Samples = ncol(dds_obj),
    Genes_tested = sum(!is.na(res$pvalue)),
    Significant_padj = sum(res$padj < alpha, na.rm = TRUE),
    Upregulated_in_AD = sum(
      res$padj < alpha & res$log2FoldChange > 0,
      na.rm = TRUE
    ),
    Downregulated_in_AD = sum(
      res$padj < alpha & res$log2FoldChange < 0,
      na.rm = TRUE
    ),
    Design = paste(
      deparse(designs[[study]]),
      collapse = ""
    )
  )
}

# ------------------------------------------------------------
# 7. Combined exports
# ------------------------------------------------------------

combined_results <- do.call(rbind, all_results)

write.table(
  combined_results,
  file.path(output_dir, "ALL_STUDIES_differential_expression.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = "NA"
)

de_summary <- do.call(rbind, summary_list)

write.table(
  de_summary,
  file.path(output_dir, "DESeq2_study_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Record analysis settings
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

writeLines(
  c(
    "Contrast: AD vs Control",
    paste("Adjusted p-value threshold:", alpha),
    "",
    vapply(studies, function(study) {
      paste(study, ":", deparse(designs[[study]]))
    }, character(1))
  ),
  file.path(output_dir, "analysis_settings.txt")
)

# ------------------------------------------------------------
# 9. Final summary
# ------------------------------------------------------------

print(de_summary)

cat("\n====================================\n")
cat("DESeq2 ANALYSIS COMPLETE\n")
cat("Output directory:", output_dir, "\n")
cat("Studies processed:", length(studies), "\n")
cat("====================================\n")

