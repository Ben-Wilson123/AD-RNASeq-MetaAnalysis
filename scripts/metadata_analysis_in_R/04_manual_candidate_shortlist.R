
# ============================================================
# SCRIPT 04: SECOND-STAGE BULK RNA-SEQ CANDIDATE SCREENING
#
# Project: Alzheimer's disease GEO transcriptomics
#
# Purpose:
#   Further prioritize the 66 potential candidates from
#   Script 03 with explicit RNA-seq evidence.
#
#   This script:
#     1. Selects the 66 RNA-seq candidates.
#     2. Evaluates available biological and modality evidence.
#     3. Calculates a transparent review-priority score.
#     4. Assigns preliminary review tiers.
#     5. Retains all selected candidates, including those
#        with incomplete metadata.
#
# Important:
#   - Does not modify Scripts 01-03.
#   - Does not download GEO data.
#   - Does not establish final study eligibility.
#   - Does not treat GEO sample counts as donor counts.
#
# Input:
#   metadata/GEO_metadata_559_clean/
#   bulk_candidate_screening.tsv
#
# Outputs:
#   bulk_second_stage_screening.tsv
#   bulk_second_stage_screening_summary.txt
#
# ============================================================


# 1. DIRECTORIES
# ------------------------------------------------------------

input_file <- file.path(
  "metadata",
  "GEO_metadata_559_clean",
  "bulk_candidate_screening.tsv"
)

output_dir <- file.path(
  "metadata",
  "GEO_metadata_559_clean"
)

output_file <- file.path(
  output_dir,
  "bulk_second_stage_screening.tsv"
)

summary_file <- file.path(
  output_dir,
  "bulk_second_stage_screening_summary.txt"
)


# 2. READ INPUT
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

geo <- read.delim(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "GSE",
  "title",
  "sample_count",
  "human_evidence",
  "AD_evidence",
  "brain_evidence",
  "postmortem_evidence",
  "modality_evidence",
  "healthy_control_evidence",
  "AD_control_evidence",
  "screening_category"
)

missing_columns <- setdiff(
  required_columns,
  names(geo)
)

if (length(missing_columns) > 0) {
  stop(
    "Required columns missing: ",
    paste(missing_columns, collapse = ", ")
  )
}


# 3. SELECT THE 66 RNA-SEQ CANDIDATES
# ------------------------------------------------------------

eligible_modalities <- c(
  "Explicit conventional bulk RNA-seq evidence",
  "Explicit RNA-seq; bulk requires confirmation"
)

candidates <- geo[
  geo$screening_category == "Potential candidate" &
    geo$modality_evidence %in% eligible_modalities,
  ,
  drop = FALSE
]

if (nrow(candidates) == 0) {
  stop("No candidates matched the specified screening criteria.")
}

if (anyDuplicated(candidates$GSE)) {
  stop("Duplicate GSE accessions detected.")
}


# 4. EVIDENCE INTERPRETATION HELPERS
# ------------------------------------------------------------

# Convert missing values to empty strings.

clean_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(tolower(x))
}


# Identify positive evidence while avoiding obvious
# negative or uncertain statements.

has_positive_evidence <- function(x, pattern) {

  x <- clean_text(x)

  positive <- grepl(
    pattern,
    x,
    perl = TRUE
  )

  negative <- grepl(
    "not identified|not confirmed|not specified|no evidence|absent|unclear|unknown|negative",
    x,
    perl = TRUE
  )

  positive & !negative
}


# 5. CREATE EVIDENCE FLAGS
# ------------------------------------------------------------

candidates$evidence_explicit_bulk <-
  candidates$modality_evidence ==
  "Explicit conventional bulk RNA-seq evidence"

candidates$evidence_rnaseq_unconfirmed_bulk <-
  candidates$modality_evidence ==
  "Explicit RNA-seq; bulk requires confirmation"


candidates$evidence_postmortem <-
  has_positive_evidence(
    candidates$postmortem_evidence,
    "confirmed|postmortem|post-mortem|autopsy|brain bank"
  )


candidates$evidence_human <-
  has_positive_evidence(
    candidates$human_evidence,
    "human|identified|confirmed"
  )


candidates$evidence_brain <-
  has_positive_evidence(
    candidates$brain_evidence,
    "brain|cortex|hippocampus|identified|confirmed"
  )


candidates$evidence_AD <-
  has_positive_evidence(
    candidates$AD_evidence,
    "alzheimer|\\bAD\\b|identified|confirmed"
  )


candidates$evidence_healthy_control <-
  has_positive_evidence(
    candidates$healthy_control_evidence,
    "healthy|cognitively normal|cognitively unimpaired|non-demented|identified|confirmed"
  )


candidates$evidence_AD_and_healthy_control <-
  has_positive_evidence(
    candidates$AD_control_evidence,
    "AD case and healthy-control|both AD.*healthy|AD.*healthy.*control"
  )


# 6. SAMPLE COUNT
# ------------------------------------------------------------

candidates$sample_count_numeric <- suppressWarnings(
  as.numeric(
    as.character(candidates$sample_count)
  )
)

# Sample count is only a weak prioritization signal.
# It does NOT represent confirmed independent donors.

candidates$evidence_sample_count <- ifelse(
  !is.na(candidates$sample_count_numeric) &
    candidates$sample_count_numeric >= 15,
  2,
  ifelse(
    !is.na(candidates$sample_count_numeric) &
      candidates$sample_count_numeric >= 8,
    1,
    0
  )
)


# 7. TRANSPARENT PRIORITY SCORE
# ------------------------------------------------------------

# Explicit conventional bulk evidence: 4 points
# RNA-seq, bulk unconfirmed:             2 points
# Confirmed postmortem evidence:         4 points
# Human evidence:                        1 point
# Brain evidence:                        1 point
# AD evidence:                           1 point
# AD + healthy control evidence:         3 points
# Sample count >= 8:                     1 point
# Sample count >= 15:                    2 points

candidates$review_priority_score <-
  ifelse(
    candidates$evidence_explicit_bulk,
    4,
    2
  ) +
  ifelse(candidates$evidence_postmortem, 4, 0) +
  ifelse(candidates$evidence_human, 1, 0) +
  ifelse(candidates$evidence_brain, 1, 0) +
  ifelse(candidates$evidence_AD, 1, 0) +
  ifelse(
    candidates$evidence_AD_and_healthy_control,
    3,
    0
  ) +
  candidates$evidence_sample_count


# 8. ASSIGN REVIEW TIERS
# ------------------------------------------------------------

candidates$review_priority_tier <- ifelse(
  candidates$review_priority_score >= 11,
  "Tier 1 - Highest review priority",
  ifelse(
    candidates$review_priority_score >= 7,
    "Tier 2 - Intermediate review priority",
    "Tier 3 - Additional investigation"
  )
)


# 9. GENERATE REVIEW NOTES
# ------------------------------------------------------------

candidates$second_stage_review_notes <- vapply(
  seq_len(nrow(candidates)),
  function(i) {

    notes <- character(0)

    if (candidates$evidence_explicit_bulk[i]) {
      notes <- c(notes, "Explicit conventional bulk RNA-seq")
    } else {
      notes <- c(notes, "Bulk modality requires confirmation")
    }

    if (candidates$evidence_postmortem[i]) {
      notes <- c(notes, "Postmortem evidence identified")
    } else {
      notes <- c(notes, "Postmortem status requires verification")
    }

    if (candidates$evidence_AD_and_healthy_control[i]) {
      notes <- c(notes, "AD and healthy-control evidence identified")
    } else {
      notes <- c(notes, "AD/control groups require sample-level review")
    }

    if (!candidates$evidence_brain[i]) {
      notes <- c(notes, "Brain tissue evidence requires verification")
    }

    if (
      is.na(candidates$sample_count_numeric[i])
    ) {
      notes <- c(notes, "Sample count unavailable or unparsed")
    }

    paste(notes, collapse = "; ")
  },
  character(1)
)


# 10. SORT CANDIDATES
# ------------------------------------------------------------

candidates <- candidates[
  order(
    -candidates$review_priority_score,
    -candidates$evidence_postmortem,
    -candidates$evidence_explicit_bulk,
    candidates$GSE
  ),
  ,
  drop = FALSE
]

candidates$review_rank <- seq_len(nrow(candidates))


# 11. EXPORT RESULTS
# ------------------------------------------------------------

write.table(
  candidates,
  output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)


# 12. GENERATE SUMMARY
# ------------------------------------------------------------

tier_counts <- table(
  factor(
    candidates$review_priority_tier,
    levels = c(
      "Tier 1 - Highest review priority",
      "Tier 2 - Intermediate review priority",
      "Tier 3 - Additional investigation"
    )
  )
)

modality_counts <- table(
  factor(
    candidates$modality_evidence,
    levels = eligible_modalities
  )
)

summary_lines <- c(
  "ALZHEIMER'S GEO SECOND-STAGE BULK RNA-SEQ SCREENING",
  "====================================================",
  "",
  paste("Total candidates selected:", nrow(candidates)),
  paste("Unique GSE accessions:", length(unique(candidates$GSE))),
  "",
  "REVIEW PRIORITY DISTRIBUTION",
  "----------------------------"
)

for (i in seq_along(tier_counts)) {
  summary_lines <- c(
    summary_lines,
    paste(
      names(tier_counts)[i],
      ":",
      as.integer(tier_counts[i])
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "MODALITY DISTRIBUTION",
  "--------------------"
)

for (i in seq_along(modality_counts)) {
  summary_lines <- c(
    summary_lines,
    paste(
      names(modality_counts)[i],
      ":",
      as.integer(modality_counts[i])
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "BIOLOGICAL EVIDENCE COUNTS",
  "-------------------------",
  paste(
    "Postmortem evidence:",
    sum(candidates$evidence_postmortem)
  ),
  paste(
    "Human evidence:",
    sum(candidates$evidence_human)
  ),
  paste(
    "Brain evidence:",
    sum(candidates$evidence_brain)
  ),
  paste(
    "AD evidence:",
    sum(candidates$evidence_AD)
  ),
  paste(
    "Healthy-control evidence:",
    sum(candidates$evidence_healthy_control)
  ),
  paste(
    "Both AD and healthy-control evidence:",
    sum(candidates$evidence_AD_and_healthy_control)
  ),
  "",
  "RANKED REVIEW ORDER",
  "-------------------"
)

for (i in seq_len(nrow(candidates))) {
  summary_lines <- c(
    summary_lines,
    paste0(
      candidates$review_rank[i],
      ". ",
      candidates$GSE[i],
      " | Score: ",
      candidates$review_priority_score[i],
      " | ",
      candidates$review_priority_tier[i],
      " | ",
      candidates$title[i]
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "SCORING INTERPRETATION",
  "----------------------",
  "Explicit conventional bulk RNA-seq: 4 points",
  "RNA-seq; bulk unconfirmed: 2 points",
  "Postmortem evidence: 4 points",
  "Human evidence: 1 point",
  "Brain evidence: 1 point",
  "AD evidence: 1 point",
  "AD and healthy-control evidence: 3 points",
  "Sample count >= 8: 1 point",
  "Sample count >= 15: 2 points",
  "",
  "Tier 1: Score >= 11",
  "Tier 2: Score 7-10",
  "Tier 3: Score < 7",
  "",
  "IMPORTANT LIMITATIONS",
  "---------------------",
  "Scores prioritize manual review; they do not establish eligibility.",
  "Missing evidence does not automatically exclude a study.",
  "GEO sample counts are not confirmed independent donor counts.",
  "Bulk modality must be verified using study-level documentation.",
  "AD and control groups must be verified using sample-level metadata.",
  "Raw integer count availability must be checked separately.",
  "Studies with overlapping cohorts must not be counted independently.",
  "",
  "OUTPUT FILES",
  "------------",
  output_file,
  summary_file
)

writeLines(
  summary_lines,
  summary_file
)


# 13. VALIDATION
# ------------------------------------------------------------

cat("\n============================================\n")
cat("SECOND-STAGE SCREENING COMPLETE\n")
cat("============================================\n")

cat("Candidates selected:", nrow(candidates), "\n")
cat("Unique accessions:", length(unique(candidates$GSE)), "\n")
cat("Output columns:", ncol(candidates), "\n")

cat("\nReview priority distribution:\n")
print(tier_counts)

cat("\nModality distribution:\n")
print(modality_counts)

cat("\nOutput files:\n")
cat(output_file, "\n")
cat(summary_file, "\n")

cat("\n============================================\n")
