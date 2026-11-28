
# ============================================================
# SCRIPT 04: ALZHEIMER'S GEO CANDIDATE PRIORITIZATION
#
# Purpose:
#   Identify and rank promising GEO studies for an
#   Alzheimer's disease human postmortem brain RNA-seq
#   meta-analysis.
#
# Input:
#   GEO_count_data_screening/
#     comprehensive_study_review.tsv
#     comprehensive_sample_review.tsv
#     comprehensive_expression_inventory.tsv
#
# Output:
#   GEO_count_data_screening/
#     candidate_prioritization/
#       ranked_candidates.tsv
#       manual_candidate_review.tsv
#       candidate_prioritization_summary.txt
#       candidate_file_inventory.tsv
#
# IMPORTANT:
#   - Does NOT download expression files.
#   - Does NOT download FASTQ/SRA data.
#   - Does NOT declare biological eligibility.
#   - Preserves uncertain and contradictory evidence.
#   - Prioritizes human postmortem brain studies.
#   - Keeps bulk and single-cell studies distinguishable.
#
# ============================================================


# 1. PROJECT DIRECTORIES
# ============================================================

project_dir <- "/Users/illusorymist/Desktop/HDS_Computing_Final"

screening_dir <- file.path(
  project_dir,
  "GEO_count_data_screening"
)

output_dir <- file.path(
  screening_dir,
  "candidate_prioritization"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 2. READ EXISTING SCREENING OUTPUTS
# ============================================================

study_file <- file.path(
  screening_dir,
  "comprehensive_study_review.tsv"
)

sample_file <- file.path(
  screening_dir,
  "comprehensive_sample_review.tsv"
)

inventory_file <- file.path(
  screening_dir,
  "comprehensive_expression_inventory.tsv"
)

required_files <- c(
  study_file,
  inventory_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    "Missing required input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

read_tsv <- function(path) {
  read.delim(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    na.strings = c("", "NA")
  )
}

study_review <- read_tsv(study_file)
expression_inventory <- read_tsv(inventory_file)

if (file.exists(sample_file)) {
  sample_review <- read_tsv(sample_file)
} else {
  sample_review <- NULL
  warning("Sample review file not found.")
}

if (!"GSE" %in% names(study_review)) {
  stop("The study review table does not contain a GSE column.")
}

if (!"GSE" %in% names(expression_inventory)) {
  stop("The expression inventory does not contain a GSE column.")
}

study_review$GSE <- as.character(study_review$GSE)
expression_inventory$GSE <- as.character(
  expression_inventory$GSE
)


# 3. HELPER FUNCTIONS
# ============================================================

get_column <- function(data, column, default = NA) {
  
  if (column %in% names(data)) {
    return(data[[column]])
  }
  
  rep(default, nrow(data))
}


as_flag <- function(x) {
  
  if (is.logical(x)) {
    return(!is.na(x) & x)
  }
  
  if (is.numeric(x)) {
    return(!is.na(x) & x > 0)
  }
  
  x <- tolower(trimws(as.character(x)))
  
  !is.na(x) & x %in% c(
    "true", "t", "1", "yes", "y"
  )
}


as_number <- function(x) {
  
  suppressWarnings(
    as.numeric(as.character(x))
  )
}


safe_count <- function(data, column) {
  
  x <- as_number(get_column(data, column, 0))
  
  x[is.na(x)] <- 0
  
  x
}


collapse_values <- function(x) {
  
  x <- unique(as.character(x))
  
  x <- x[
    !is.na(x) &
      nzchar(trimws(x))
  ]
  
  paste(x, collapse = "; ")
}


# 4. CLASSIFY EXPRESSION FILES
# ============================================================

inventory_class <- as.character(
  get_column(expression_inventory, "file_class", "")
)

inventory_candidate <- as_flag(
  get_column(expression_inventory, "expression_candidate", FALSE)
)

raw_count_flag <- as_flag(
  get_column(expression_inventory, "raw_count_file", FALSE)
)

normalized_flag <- as_flag(
  get_column(expression_inventory, "normalized_file", FALSE)
)

potential_flag <- as_flag(
  get_column(expression_inventory, "potential_matrix_file", FALSE)
)

tenx_flag <- as_flag(
  get_column(expression_inventory, "tenx_matrix_file", FALSE)
)

# Include recognized expression classes even if the original
# expression_candidate field is missing or incomplete.

recognized_class <- inventory_class %in% c(
  "raw_counts",
  "normalized_expression",
  "potential_expression_matrix",
  "10x_matrix_component"
)

expression_inventory$candidate_for_review <-
  inventory_candidate |
  raw_count_flag |
  normalized_flag |
  potential_flag |
  tenx_flag |
  recognized_class


# 5. SUMMARIZE EXPRESSION INVENTORY BY STUDY
# ============================================================

candidate_inventory <- expression_inventory[
  expression_inventory$candidate_for_review,
  ,
  drop = FALSE
]

if (nrow(candidate_inventory) > 0) {
  
  inventory_groups <- split(
    candidate_inventory,
    candidate_inventory$GSE
  )
  
  expression_summary <- do.call(
    rbind,
    lapply(names(inventory_groups), function(gse) {
      
      x <- inventory_groups[[gse]]
      
      data.frame(
        GSE = gse,
        
        inventory_candidate_file_count = nrow(x),
        
        inventory_candidate_filenames =
          collapse_values(
            get_column(x, "filename", "")
          ),
        
        inventory_candidate_classes =
          collapse_values(
            get_column(x, "file_class", "")
          ),
        
        inventory_has_raw_counts =
          any(as_flag(get_column(x, "raw_count_file", FALSE))) |
          any(get_column(x, "file_class", "") == "raw_counts"),
        
        inventory_has_normalized =
          any(as_flag(get_column(x, "normalized_file", FALSE))) |
          any(get_column(x, "file_class", "") == "normalized_expression"),
        
        inventory_has_potential_matrix =
          any(as_flag(get_column(x, "potential_matrix_file", FALSE))) |
          any(get_column(x, "file_class", "") == "potential_expression_matrix"),
        
        inventory_has_10x =
          any(as_flag(get_column(x, "tenx_matrix_file", FALSE))) |
          any(get_column(x, "file_class", "") == "10x_matrix_component"),
        
        stringsAsFactors = FALSE
      )
    })
  )
  
  rownames(expression_summary) <- NULL
  
} else {
  
  expression_summary <- data.frame(
    GSE = character(),
    inventory_candidate_file_count = numeric(),
    inventory_candidate_filenames = character(),
    inventory_candidate_classes = character(),
    inventory_has_raw_counts = logical(),
    inventory_has_normalized = logical(),
    inventory_has_potential_matrix = logical(),
    inventory_has_10x = logical()
  )
}


# Save candidate file inventory for later review.

write.table(
  candidate_inventory,
  file.path(
    output_dir,
    "candidate_file_inventory.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)


# 6. MERGE EXPRESSION SUMMARY WITH STUDY REVIEW
# ============================================================

# Remove any old copies of the new summary columns.
# This prevents duplicate .x/.y columns.

new_columns <- setdiff(
  names(expression_summary),
  "GSE"
)

study_review <- study_review[
  ,
  setdiff(names(study_review), new_columns),
  drop = FALSE
]

study_review <- merge(
  study_review,
  expression_summary,
  by = "GSE",
  all.x = TRUE,
  sort = FALSE
)

# Replace missing inventory flags with FALSE.

inventory_flag_columns <- c(
  "inventory_has_raw_counts",
  "inventory_has_normalized",
  "inventory_has_potential_matrix",
  "inventory_has_10x"
)

for (nm in inventory_flag_columns) {
  
  if (nm %in% names(study_review)) {
    
    study_review[[nm]][
      is.na(study_review[[nm]])
    ] <- FALSE
  }
}


# 7. DEFINE THE CANDIDATE POOL
# ============================================================

screening_decision <- as.character(
  get_column(study_review, "screening_decision", "")
)

study_has_expression <- (
  as_flag(get_column(
    study_review,
    "has_expression_candidate",
    FALSE
  )) |
    safe_count(
      study_review,
      "expression_candidate_count"
    ) > 0 |
    safe_count(
      study_review,
      "inventory_candidate_file_count"
    ) > 0
)

# Retain:
#   A. Every preliminary Include.
#   B. Investigate studies with expression-file candidates.
#
# Exclude studies are not part of this candidate pool.

candidate_keep <- (
  screening_decision == "Include" |
    (
      screening_decision == "Investigate" &
        study_has_expression
    )
)

candidates <- study_review[
  candidate_keep,
  ,
  drop = FALSE
]

rownames(candidates) <- NULL

if (nrow(candidates) == 0) {
  stop("No candidates were identified. Check screening decisions and inventory.")
}


# 8. BUILD BIOLOGICAL EVIDENCE FLAGS
# ============================================================

candidates$human_sample_evidence <-
  safe_count(candidates, "human_sample_count") > 0

candidates$brain_sample_evidence <-
  safe_count(candidates, "brain_sample_count") > 0

candidates$postmortem_sample_evidence <-
  safe_count(candidates, "postmortem_sample_count") > 0

candidates$AD_sample_evidence <-
  safe_count(candidates, "AD_sample_count") > 0

candidates$control_sample_evidence <-
  safe_count(candidates, "control_sample_count") > 0

candidates$nonhuman_sample_evidence <-
  safe_count(candidates, "nonhuman_sample_count") > 0

candidates$model_sample_evidence <-
  safe_count(candidates, "model_sample_count") > 0

candidates$peripheral_sample_evidence <-
  safe_count(candidates, "peripheral_sample_count") > 0


candidates$human_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_human_evidence",
    FALSE
  ))

candidates$brain_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_brain_evidence",
    FALSE
  ))

candidates$postmortem_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_postmortem_evidence",
    FALSE
  ))

candidates$AD_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_AD_evidence",
    FALSE
  ))

candidates$control_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_control_evidence",
    FALSE
  ))

candidates$model_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_model_evidence",
    FALSE
  ))

candidates$nonhuman_study_evidence <-
  as_flag(get_column(
    candidates,
    "study_nonhuman_evidence",
    FALSE
  ))


# Combined evidence flags.
# These are evidence indicators, not confirmed eligibility.

candidates$human_evidence_any <-
  candidates$human_sample_evidence |
  candidates$human_study_evidence

candidates$brain_evidence_any <-
  candidates$brain_sample_evidence |
  candidates$brain_study_evidence

candidates$postmortem_evidence_any <-
  candidates$postmortem_sample_evidence |
  candidates$postmortem_study_evidence

candidates$AD_evidence_any <-
  candidates$AD_sample_evidence |
  candidates$AD_study_evidence

candidates$control_evidence_any <-
  candidates$control_sample_evidence |
  candidates$control_study_evidence

candidates$nonhuman_evidence_any <-
  candidates$nonhuman_sample_evidence |
  candidates$nonhuman_study_evidence

candidates$model_evidence_any <-
  candidates$model_sample_evidence |
  candidates$model_study_evidence


# 9. PRESERVE CONTRADICTIONS AND UNCERTAINTY
# ============================================================

candidates$biological_conflict <- (
  candidates$nonhuman_evidence_any |
    candidates$model_evidence_any |
    candidates$peripheral_sample_evidence
)

candidates$missing_human_evidence <-
  !candidates$human_evidence_any

candidates$missing_brain_evidence <-
  !candidates$brain_evidence_any

candidates$missing_postmortem_evidence <-
  !candidates$postmortem_evidence_any

candidates$missing_AD_evidence <-
  !candidates$AD_evidence_any

candidates$missing_control_evidence <-
  !candidates$control_evidence_any

# Keep original categorical classifications for manual inspection.

candidates$postmortem_status_review <-
  as.character(get_column(
    candidates,
    "postmortem_status",
    "Unknown"
  ))

candidates$tissue_status_review <-
  as.character(get_column(
    candidates,
    "tissue_status",
    "Unknown"
  ))

candidates$diagnosis_status_review <-
  as.character(get_column(
    candidates,
    "diagnosis_status",
    "Unknown"
  ))


# 10. CLASSIFY MODALITY
# ============================================================

modality_text <- as.character(
  get_column(candidates, "modality", "Unclear - verify")
)

single_cell_evidence <- (
  as_flag(get_column(
    candidates,
    "study_single_cell_evidence",
    FALSE
  )) |
    safe_count(candidates, "single_cell_sample_count") > 0
)

bulk_evidence <- (
  as_flag(get_column(
    candidates,
    "study_bulk_evidence",
    FALSE
  )) |
    safe_count(candidates, "bulk_sample_count") > 0
)

candidates$modality_group <- ifelse(
  single_cell_evidence & bulk_evidence,
  "Mixed - verify",
  ifelse(
    single_cell_evidence,
    "Single-cell/single-nucleus",
    ifelse(
      bulk_evidence,
      "Bulk",
      "Unclear - verify"
    )
  )
)

# Preserve the original modality classification too.
candidates$modality_original <- modality_text


# 11. CLASSIFY EXPRESSION DATA
# ============================================================

candidates$has_raw_counts_candidate <-
  as_flag(get_column(
    candidates,
    "has_raw_counts",
    FALSE
  )) |
  as_flag(get_column(
    candidates,
    "inventory_has_raw_counts",
    FALSE
  ))

candidates$has_normalized_candidate <-
  as_flag(get_column(
    candidates,
    "has_normalized_expression",
    FALSE
  )) |
  as_flag(get_column(
    candidates,
    "inventory_has_normalized",
    FALSE
  ))

candidates$has_potential_matrix_candidate <-
  as_flag(get_column(
    candidates,
    "has_potential_matrix",
    FALSE
  )) |
  as_flag(get_column(
    candidates,
    "inventory_has_potential_matrix",
    FALSE
  ))

candidates$has_10x_candidate <-
  as_flag(get_column(
    candidates,
    "has_10x_components",
    FALSE
  )) |
  as_flag(get_column(
    candidates,
    "inventory_has_10x",
    FALSE
  ))

candidates$expression_category <- ifelse(
  candidates$has_raw_counts_candidate,
  "Raw-count candidate",
  ifelse(
    candidates$has_normalized_candidate,
    "Normalized-expression candidate",
    ifelse(
      candidates$has_10x_candidate,
      "10x matrix candidate",
      "Potential matrix - inspect"
    )
  )
)


# 12. PRIORITIZATION SCORE
# ============================================================

# Scores prioritize evidence for manual review.
# They do NOT establish biological eligibility.

candidates$priority_score <- 0

# Human evidence
candidates$priority_score <-
  candidates$priority_score +
  ifelse(candidates$human_sample_evidence, 3, 0) +
  ifelse(candidates$human_study_evidence, 1, 0)

# Brain tissue evidence
candidates$priority_score <-
  candidates$priority_score +
  ifelse(candidates$brain_sample_evidence, 3, 0) +
  ifelse(candidates$brain_study_evidence, 1, 0)

# Postmortem evidence
candidates$priority_score <-
  candidates$priority_score +
  ifelse(candidates$postmortem_sample_evidence, 4, 0) +
  ifelse(candidates$postmortem_study_evidence, 2, 0)

# AD and control evidence
candidates$priority_score <-
  candidates$priority_score +
  ifelse(candidates$AD_sample_evidence, 2, 0) +
  ifelse(candidates$AD_study_evidence, 1, 0) +
  ifelse(candidates$control_sample_evidence, 2, 0) +
  ifelse(candidates$control_study_evidence, 1, 0)

# Expression data evidence
candidates$priority_score <-
  candidates$priority_score +
  ifelse(candidates$has_raw_counts_candidate, 3, 0) +
  ifelse(candidates$has_normalized_candidate, 2, 0) +
  ifelse(candidates$has_10x_candidate, 2, 0) +
  ifelse(
    candidates$has_potential_matrix_candidate,
    1,
    0
  )

# Contradictory evidence does not automatically exclude a study.
# It is flagged for manual investigation.


# 13. ASSIGN PRIORITY TIERS
# ============================================================

candidates$priority_tier <- ifelse(
  candidates$human_sample_evidence &
    candidates$brain_sample_evidence &
    candidates$postmortem_sample_evidence &
    candidates$AD_sample_evidence &
    candidates$control_sample_evidence &
    study_has_expression[
      match(candidates$GSE, study_review$GSE)
    ],
  "Tier 1 - strong sample-level evidence",
  ifelse(
    candidates$priority_score >= 12,
    "Tier 2 - high priority",
    ifelse(
      candidates$priority_score >= 7,
      "Tier 3 - investigate",
      "Tier 4 - lower priority"
    )
  )
)

# Tier 1 means all required sample-level evidence indicators
# are present. It is still NOT a confirmed inclusion.


# 14. CREATE MANUAL REVIEW FIELDS
# ============================================================

candidates$review_human_postmortem_brain <- ""

candidates$review_AD_control_groups <- ""

candidates$review_modality <- ""

candidates$review_brain_region <- ""

candidates$review_donor_independence <- ""

candidates$review_expression_file_contents <- ""

candidates$review_expression_compatibility <- ""

candidates$review_final_decision <- ""

candidates$review_notes <- ""


# 15. CREATE RANKED OUTPUT
# ============================================================

candidates <- candidates[
  order(
    -candidates$priority_score,
    candidates$GSE
  ),
  ,
  drop = FALSE
]

candidates$priority_rank <- seq_len(nrow(candidates))


# 16. CREATE A COMPACT MANUAL REVIEW TABLE
# ============================================================

review_columns <- c(
  "priority_rank",
  "priority_tier",
  "priority_score",
  "GSE",
  "title",
  "screening_decision",
  "modality_group",
  "modality_original",
  "expression_category",
  "postmortem_status_review",
  "tissue_status_review",
  "diagnosis_status_review",
  "human_sample_count",
  "brain_sample_count",
  "postmortem_sample_count",
  "AD_sample_count",
  "control_sample_count",
  "human_evidence_any",
  "brain_evidence_any",
  "postmortem_evidence_any",
  "AD_evidence_any",
  "control_evidence_any",
  "biological_conflict",
  "inventory_candidate_file_count",
  "inventory_candidate_filenames",
  "inventory_candidate_classes",
  "missing_human_evidence",
  "missing_brain_evidence",
  "missing_postmortem_evidence",
  "missing_AD_evidence",
  "missing_control_evidence",
  "review_human_postmortem_brain",
  "review_AD_control_groups",
  "review_modality",
  "review_brain_region",
  "review_donor_independence",
  "review_expression_file_contents",
  "review_expression_compatibility",
  "review_final_decision",
  "review_notes"
)

review_columns <- intersect(
  review_columns,
  names(candidates)
)

manual_review <- candidates[
  ,
  review_columns,
  drop = FALSE
]


# 17. SAVE OUTPUT FILES
# ============================================================

write.table(
  candidates,
  file.path(
    output_dir,
    "ranked_candidates.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

write.table(
  manual_review,
  file.path(
    output_dir,
    "manual_candidate_review.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)


# 18. GENERATE SUMMARY REPORT
# ============================================================

summary_file <- file.path(
  output_dir,
  "candidate_prioritization_summary.txt"
)

sink(summary_file)

cat("============================================\n")
cat("GEO CANDIDATE PRIORITIZATION SUMMARY\n")
cat("============================================\n\n")

cat("Total original studies:",
    nrow(study_review), "\n")

cat("Candidate studies:",
    nrow(candidates), "\n\n")

cat("Screening decision distribution:\n")
print(table(candidates$screening_decision))

cat("\nPriority tier distribution:\n")
print(table(candidates$priority_tier))

cat("\nModality distribution:\n")
print(table(candidates$modality_group))

cat("\nExpression category distribution:\n")
print(table(candidates$expression_category))

cat("\nBiological evidence coverage:\n")

cat("Human sample evidence:",
    sum(candidates$human_sample_evidence), "\n")

cat("Brain sample evidence:",
    sum(candidates$brain_sample_evidence), "\n")

cat("Postmortem sample evidence:",
    sum(candidates$postmortem_sample_evidence), "\n")

cat("AD sample evidence:",
    sum(candidates$AD_sample_evidence), "\n")

cat("Control sample evidence:",
    sum(candidates$control_sample_evidence), "\n")

cat("\nStudies with contradictory/model/peripheral evidence:",
    sum(candidates$biological_conflict), "\n")

cat("\nCandidate file categories:\n")

cat("Raw-count candidates:",
    sum(candidates$has_raw_counts_candidate), "\n")

cat("Normalized-expression candidates:",
    sum(candidates$has_normalized_candidate), "\n")

cat("Potential matrix candidates:",
    sum(candidates$has_potential_matrix_candidate), "\n")

cat("10x matrix candidates:",
    sum(candidates$has_10x_candidate), "\n")

cat("\nTop 20 prioritized candidates:\n")

print(
  candidates[
    seq_len(min(20, nrow(candidates))),
    c(
      "priority_rank",
      "GSE",
      "priority_score",
      "priority_tier",
      "modality_group",
      "expression_category"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\n============================================\n")
cat("IMPORTANT INTERPRETATION\n")
cat("============================================\n")

cat(
  "Priority tiers are screening aids, not confirmed\n",
  "biological eligibility decisions.\n\n"
)

cat(
  "No expression files were downloaded by this script.\n\n"
)

cat(
  "Human postmortem brain tissue, AD/control group\n",
  "composition, donor independence, and expression\n",
  "file contents still require manual verification.\n"
)

sink()


# 19. FINAL CONSOLE REPORT
# ============================================================

cat("\n============================================\n")
cat("CANDIDATE PRIORITIZATION COMPLETE\n")
cat("============================================\n")

cat("Original studies:", nrow(study_review), "\n")
cat("Candidates:", nrow(candidates), "\n")

cat("\nPriority tiers:\n")
print(table(candidates$priority_tier))

cat("\nModality:\n")
print(table(candidates$modality_group))

cat("\nOutput directory:\n")
cat(output_dir, "\n")

cat("\nSaved files:\n")
cat("1. ranked_candidates.tsv\n")
cat("2. manual_candidate_review.tsv\n")
cat("3. candidate_file_inventory.tsv\n")
cat("4. candidate_prioritization_summary.txt\n")

cat("\nNo expression files were downloaded.\n")
