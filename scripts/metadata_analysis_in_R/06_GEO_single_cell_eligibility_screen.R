
# ============================================================
# SCRIPT 06: GEO SINGLE-CELL ELIGIBILITY SCREENING
#
# Purpose:
#   Prepare single-cell and single-nucleus GEO candidates
#   for detailed manual eligibility review.
#
# Input:
#   manual_eligibility_review.tsv
#
# Outputs:
#   single_cell_eligibility_review.tsv
#   single_cell_review_summary.txt
#   single_cell_batches/
#
# Scope:
#   Human Alzheimer's disease brain transcriptomics
#
# Includes:
#   scRNA-seq
#   snRNA-seq
#
# Does NOT:
#   - Download expression matrices
#   - Download FASTQ/SRA files
#   - Modify previous screening tables
# ============================================================


# 1. PROJECT PATHS --------------------------------------------

project_dir <- file.path(
  path.expand("~"),
  "Desktop",
  "HDS_Computing_Final"
)

output_dir <- file.path(
  project_dir,
  "GEO_count_data_screening",
  "candidate_prioritization"
)

input_file <- file.path(
  output_dir,
  "manual_eligibility_review.tsv"
)

review_dir <- file.path(
  output_dir,
  "single_cell_batches"
)

dir.create(
  review_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. LOAD MASTER REVIEW TABLE ---------------------------------

if (!file.exists(input_file)) {
  stop("Manual eligibility review table not found.")
}

review <- read.delim(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "GSE",
  "review_modality",
  "modality_rank",
  "priority_score",
  "title"
)

missing_columns <- setdiff(
  required_columns,
  names(review)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}


# 3. SELECT SINGLE-CELL CANDIDATES ----------------------------

single_cell <- review[
  review$review_modality ==
    "Single-cell/single-nucleus",
  ,
  drop = FALSE
]

if (nrow(single_cell) == 0) {
  stop("No single-cell candidates were found.")
}

if (anyDuplicated(single_cell$GSE)) {
  stop("Duplicate GSE accessions found.")
}

# Preserve original ranking.
single_cell <- single_cell[
  order(single_cell$modality_rank),
  ,
  drop = FALSE
]


# 4. ADD SINGLE-CELL REVIEW FIELDS ----------------------------

# These fields are specifically designed to assess
# single-cell and single-nucleus study suitability.

sc_review_columns <- c(
  
  # Technology verification
  "assay_type_confirmed",
  "cell_or_nucleus",
  "sequencing_platform",
  
  # Biological eligibility
  "human_sample_confirmed",
  "brain_tissue_confirmed",
  "postmortem_confirmed",
  "AD_cohort_confirmed",
  "control_cohort_confirmed",
  
  # Cohort characteristics
  "brain_region_confirmed",
  "AD_diagnosis_definition",
  "control_definition",
  "AD_donor_count",
  "control_donor_count",
  "independent_donors_confirmed",
  
  # Expression data
  "expression_matrix_format",
  "raw_counts_confirmed",
  "normalized_data_available",
  "cell_annotations_available",
  "sample_metadata_available",
  
  # Dataset integrity
  "potential_cohort_overlap",
  "study_design_notes",
  "expression_data_notes",
  
  # Final review
  "biological_eligibility",
  "technical_eligibility",
  "final_eligibility",
  "exclusion_reason",
  "manual_review_notes"
)

# Add only fields that do not already exist.
# This preserves information if the script is rerun.

for (column in sc_review_columns) {
  
  if (!column %in% names(single_cell)) {
    single_cell[[column]] <- ""
  }
}


# 5. ADD REVIEW BATCHES ---------------------------------------

# Ten studies per batch.

single_cell$review_batch <- ceiling(
  single_cell$modality_rank / 10
)


# 6. SAVE MASTER SINGLE-CELL REVIEW TABLE ---------------------

master_output <- file.path(
  output_dir,
  "single_cell_eligibility_review.tsv"
)

write.table(
  single_cell,
  master_output,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)


# 7. CREATE REVIEW BATCH FILES --------------------------------

batches <- sort(
  unique(single_cell$review_batch)
)

for (batch in batches) {
  
  batch_data <- single_cell[
    single_cell$review_batch == batch,
    ,
    drop = FALSE
  ]
  
  batch_file <- file.path(
    review_dir,
    paste0(
      "single_cell_eligibility_batch_",
      batch,
      ".tsv"
    )
  )
  
  write.table(
    batch_data,
    batch_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}


# 8. GENERATE SUMMARY -----------------------------------------

summary_file <- file.path(
  output_dir,
  "single_cell_review_summary.txt"
)

sink(summary_file)

cat("SINGLE-CELL GEO ELIGIBILITY REVIEW\n")
cat("==================================\n\n")

cat("Total candidates:", nrow(single_cell), "\n\n")

cat("Original modality distribution:\n")
print(table(single_cell$modality_group))

cat("\nPriority tier distribution:\n")
print(table(single_cell$priority_tier))

cat("\nExpression category distribution:\n")
print(table(single_cell$expression_category))

cat("\nBiological conflict flags:\n")
print(table(single_cell$biological_conflict))

cat("\nReview batches:\n")
print(table(single_cell$review_batch))

cat("\nOutput files:\n")
cat(master_output, "\n")
cat(review_dir, "\n")

cat("\nNo expression data were downloaded.\n")

sink()


# 9. COMPLETION REPORT ----------------------------------------

cat("\nSCRIPT 06 COMPLETE\n")
cat("==================\n")

cat(
  "Single-cell candidates:",
  nrow(single_cell),
  "\n"
)

cat(
  "Review batches:",
  length(batches),
  "\n"
)

cat(
  "Master review table:\n",
  master_output,
  "\n"
)

cat(
  "Batch directory:\n",
  review_dir,
  "\n"
)

cat("\nNo expression data were downloaded.\n")
