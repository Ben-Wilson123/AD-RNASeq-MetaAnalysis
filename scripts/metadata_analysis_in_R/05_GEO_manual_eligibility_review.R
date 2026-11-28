
# ============================================================
# SCRIPT 05: GEO MANUAL ELIGIBILITY REVIEW
#
# Purpose:
#   Prepare ranked bulk and single-cell GEO candidates for
#   manual biological and technical eligibility screening.
#
# Inputs:
#   bulk_top30.tsv
#   single_cell_top30.tsv
#
# Outputs:
#   manual_eligibility_review.tsv
#   manual_review_summary.txt
#   review_batches/
#
# Does NOT:
#   - Download expression matrices
#   - Download FASTQ/SRA files
#   - Modify previous screening results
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

batch_dir <- file.path(
  output_dir,
  "review_batches"
)

dir.create(
  batch_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. LOAD SHORTLISTS ------------------------------------------

bulk_file <- file.path(
  output_dir,
  "bulk_top30.tsv"
)

single_cell_file <- file.path(
  output_dir,
  "single_cell_top30.tsv"
)

if (!file.exists(bulk_file)) {
  stop("Bulk shortlist not found: ", bulk_file)
}

if (!file.exists(single_cell_file)) {
  stop("Single-cell shortlist not found: ", single_cell_file)
}

bulk <- read.delim(
  bulk_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

single_cell <- read.delim(
  single_cell_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

bulk$review_modality <- "Bulk"
single_cell$review_modality <- "Single-cell/single-nucleus"


# 3. COMBINE SHORTLISTS ---------------------------------------

all_candidates <- rbind(
  bulk,
  single_cell
)

# Preserve the original global priority rank.
# Add a separate rank within each modality.

all_candidates$modality_rank <- NA_integer_

for (modality in unique(all_candidates$review_modality)) {
  
  idx <- which(
    all_candidates$review_modality == modality
  )
  
  idx <- idx[
    order(
      -all_candidates$priority_score[idx],
      all_candidates$priority_rank[idx]
    )
  ]
  
  all_candidates$modality_rank[idx] <- seq_along(idx)
}


# 4. ADD MANUAL REVIEW FIELDS ---------------------------------

manual_columns <- c(
  "manual_human_status",
  "manual_brain_status",
  "manual_postmortem_status",
  "manual_AD_status",
  "manual_control_status",
  "manual_donor_status",
  "brain_region",
  "study_design",
  "manual_modality",
  "expression_data_status",
  "eligibility_decision",
  "exclusion_reason",
  "review_notes"
)

for (column in manual_columns) {
  all_candidates[[column]] <- ""
}

# Add a batch number within each modality.
all_candidates$review_batch <- ceiling(
  all_candidates$modality_rank / 10
)

# Put review-identification columns first.
first_columns <- c(
  "review_modality",
  "modality_rank",
  "review_batch"
)

all_candidates <- all_candidates[
  ,
  c(
    first_columns,
    setdiff(names(all_candidates), first_columns)
  ),
  drop = FALSE
]


# 5. SAVE MASTER REVIEW TABLE ---------------------------------

master_file <- file.path(
  output_dir,
  "manual_eligibility_review.tsv"
)

write.table(
  all_candidates,
  master_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)


# 6. CREATE REVIEW BATCHES ------------------------------------

for (modality in unique(all_candidates$review_modality)) {
  
  modality_data <- all_candidates[
    all_candidates$review_modality == modality,
    ,
    drop = FALSE
  ]
  
  modality_label <- if (
    modality == "Bulk"
  ) {
    "bulk"
  } else {
    "single_cell"
  }
  
  batches <- sort(
    unique(modality_data$review_batch)
  )
  
  for (batch in batches) {
    
    batch_data <- modality_data[
      modality_data$review_batch == batch,
      ,
      drop = FALSE
    ]
    
    batch_file <- file.path(
      batch_dir,
      paste0(
        modality_label,
        "_review_batch_",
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
}


# 7. GENERATE SUMMARY -----------------------------------------

summary_file <- file.path(
  output_dir,
  "manual_review_summary.txt"
)

sink(summary_file)

cat("GEO MANUAL ELIGIBILITY REVIEW\n")
cat("=============================\n\n")

cat("Total candidates:", nrow(all_candidates), "\n\n")

cat("Candidates by modality:\n")
print(table(all_candidates$review_modality))

cat("\nCandidates by review batch:\n")
print(
  table(
    all_candidates$review_modality,
    all_candidates$review_batch
  )
)

cat("\nPriority tier distribution:\n")
print(table(all_candidates$priority_tier))

cat("\nExpression category distribution:\n")
print(table(all_candidates$expression_category))

cat("\nBiological conflict flags:\n")
print(table(all_candidates$biological_conflict))

cat("\nOutput files:\n")
cat(master_file, "\n")
cat(batch_dir, "\n")

sink()


# 8. COMPLETION REPORT ----------------------------------------

cat("\nMANUAL REVIEW PREPARATION COMPLETE\n")
cat("----------------------------------\n")

cat("Total candidates:", nrow(all_candidates), "\n")

cat(
  "Bulk candidates:",
  sum(all_candidates$review_modality == "Bulk"),
  "\n"
)

cat(
  "Single-cell candidates:",
  sum(
    all_candidates$review_modality ==
      "Single-cell/single-nucleus"
  ),
  "\n"
)

cat("\nMaster review table:\n", master_file, "\n")
cat("\nReview batches:\n", batch_dir, "\n")
cat("\nNo expression data were downloaded.\n")
