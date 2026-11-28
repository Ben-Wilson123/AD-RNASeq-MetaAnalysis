
# ============================================================
# ALZHEIMER'S GEO META-ANALYSIS
# INTEGRATED STUDY AND EXPRESSION-DATA SCREENING
#
# Input: Script 1 outputs for all GEO studies
# Output: Master screening table + modality-specific candidates
#
# Requirements:
# - Human postmortem brain tissue
# - Alzheimer's disease cohort
# - Appropriate control group
# - Downloadable, usable expression matrix
#
# Bulk and single-cell/nucleus are screened separately.
# Brain region is recorded, not used as an exclusion criterion.
# Automated flags are preliminary; final eligibility requires
# manual verification of study design and file contents.
# ============================================================


# ------------------------------------------------------------
# 1. DIRECTORIES AND SETTINGS
# ------------------------------------------------------------

metadata_dir <- file.path(
  "/Users/illusorymist/Desktop/HDS_Computing_Final",
  "GEO_metadata_559"
)

output_dir <- file.path(
  "/Users/illusorymist/Desktop/HDS_Computing_Final",
  "GEO_count_data_screening"
)

study_dir <- file.path(metadata_dir, "study_metadata")
sample_dir <- file.path(metadata_dir, "sample_metadata")
inventory_dir <- file.path(metadata_dir, "supplementary_inventory")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(
  dir.exists(study_dir),
  dir.exists(sample_dir),
  dir.exists(inventory_dir)
)


# ------------------------------------------------------------
# 2. HELPER FUNCTIONS
# ------------------------------------------------------------

read_tsv <- function(path) {
  if (!file.exists(path)) return(NULL)
  
  tryCatch(
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "\"",
      comment.char = ""
    ),
    error = function(e) NULL
  )
}


collapse_values <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- unique(x[!is.na(x) & x != ""])
  paste(x, collapse = " || ")
}


get_field <- function(dat, field_name) {
  if (is.null(dat) ||
      !all(c("field", "value") %in% names(dat))) {
    return("")
  }
  
  values <- dat$value[
    tolower(dat$field) == tolower(field_name)
  ]
  
  collapse_values(values)
}


first_matching_column <- function(dat, patterns) {
  if (is.null(dat) || ncol(dat) == 0) return(NA_character_)
  
  nms <- names(dat)
  
  for (pattern in patterns) {
    hit <- grep(pattern, nms, ignore.case = TRUE, value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  
  NA_character_
}


# ------------------------------------------------------------
# 3. GET THE FULL GSE ACCESSION LIST
# ------------------------------------------------------------

accession_file <- file.path(metadata_dir, "accession_list.tsv")

if (file.exists(accession_file)) {
  
  accession_data <- read_tsv(accession_file)
  
  gse_col <- first_matching_column(
    accession_data,
    c("^GSE$", "accession")
  )
  
  if (is.na(gse_col)) {
    stop("Could not identify the GSE column in accession_list.tsv.")
  }
  
  gse_list <- unique(as.character(accession_data[[gse_col]]))
  
} else {
  
  # Fallback: recover GSEs from study metadata filenames.
  study_files <- list.files(
    study_dir,
    pattern = "_study_metadata\\.tsv$",
    full.names = FALSE
  )
  
  gse_list <- sub(
    "_study_metadata\\.tsv$",
    "",
    study_files
  )
}

# Exclude malformed study metadata
gse_list <- setdiff(gse_list, "GSE164642")

gse_list <- sort(unique(
  gse_list[grepl("^GSE[0-9]+$", gse_list)]
))

if (length(gse_list) == 0) {
  stop("No valid GSE accessions found.")
}

cat("Studies to screen:", length(gse_list), "\n")


# ------------------------------------------------------------
# 4. INVENTORY AND CLASSIFY SUPPLEMENTARY FILES
# ------------------------------------------------------------

classify_file <- function(filename) {
  
  x <- tolower(basename(filename))
  
  # Raw sequencing data
  if (grepl(
    "\\.(fastq|fq)(\\.gz)?$|\\.sra$|\\.bam$|\\.cram$",
    x
  )) {
    return("raw_sequencing")
  }
  
  # 10x / sparse matrix components
  if (grepl("matrix\\.mtx", x)) {
    return("10x_matrix_component")
  }
  
  if (grepl("barcodes\\.tsv|features\\.tsv|genes\\.tsv", x)) {
    return("10x_annotation_component")
  }
  
  # HDF5 / single-cell matrix containers
  if (grepl("\\.(h5ad|loom)$", x)) {
    return("potential_expression_matrix")
  }
  
  if (grepl("\\.h5$", x)) {
    return("potential_expression_matrix")
  }
  
  # Explicit raw-count indicators
  if (grepl(
    "raw.?counts?|gene.?counts?|read.?counts?|count.?matrix|featurecounts|htseq",
    x
  )) {
    return("raw_counts")
  }
  
  # Explicit normalized-expression indicators
  if (grepl(
    "normalized|normalised|tpm|fpkm|rpkm|vst|rlog|cpm|log2.?expression",
    x
  )) {
    return("normalized_expression")
  }
  
  # Other possible matrix formats
  if (grepl(
    "expression|matrix|counts|\\.mtx|\\.rds$|\\.rdata$|\\.rda$",
    x
  )) {
    return("potential_expression_matrix")
  }
  
  "other"
}


inventory_files <- list.files(
  inventory_dir,
  pattern = "\\.tsv$",
  full.names = TRUE,
  recursive = TRUE
)



# ============================================================
# READ AND COMBINE SUPPLEMENTARY FILE INVENTORIES
# ============================================================

inventory_list <- lapply(inventory_files, function(path) {
  
  # Read inventory file
  dat <- read_tsv(path)
  
  # Skip missing or empty files
  if (is.null(dat) || nrow(dat) == 0) {
    return(NULL)
  }
  
  # Identify GEOquery inventory columns
  filename_col <- first_matching_column(
    dat,
    c("^fname$", "filename", "file_name")
  )
  
  url_col <- first_matching_column(
    dat,
    c("^url$", "download_url")
  )
  
  size_col <- first_matching_column(
    dat,
    c("file_size", "^size$")
  )
  
  gse_col <- first_matching_column(
    dat,
    c("^GSE$", "accession")
  )
  
  # Extract filenames
  filenames <- if (!is.na(filename_col)) {
    as.character(dat[[filename_col]])
  } else {
    rep(NA_character_, nrow(dat))
  }
  
  # Extract URLs
  urls <- if (!is.na(url_col)) {
    as.character(dat[[url_col]])
  } else {
    rep(NA_character_, nrow(dat))
  }
  
  # Extract file sizes, if available
  sizes <- if (!is.na(size_col)) {
    as.character(dat[[size_col]])
  } else {
    rep(NA_character_, nrow(dat))
  }
  
  # Recover GSE accession
  if (!is.na(gse_col)) {
    
    gse_values <- as.character(dat[[gse_col]])
    
  } else {
    
    gse_from_filename <- regmatches(
      basename(path),
      regexpr("GSE[0-9]+", basename(path))
    )
    
    if (length(gse_from_filename) == 0 ||
        !nzchar(gse_from_filename)) {
      gse_from_filename <- NA_character_
    }
    
    gse_values <- rep(
      gse_from_filename,
      nrow(dat)
    )
  }
  
  # Classify supplementary files
  file_classes <- vapply(
    filenames,
    classify_file,
    character(1)
  )
  
  # Construct standardized inventory table
  data.frame(
    GSE = unname(gse_values),
    filename = unname(filenames),
    file_size = unname(sizes),
    file_url = unname(urls),
    file_class = unname(file_classes),
    inventory_source = rep(
      basename(path),
      nrow(dat)
    ),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
})

# Remove missing/empty inventory results
inventory_list <- Filter(
  Negate(is.null),
  inventory_list
)

# Combine all supplementary inventories
if (length(inventory_list) > 0) {
  
  file_inventory <- do.call(
    rbind,
    inventory_list
  )
  
  rownames(file_inventory) <- NULL
  
} else {
  
  file_inventory <- data.frame(
    GSE = character(),
    filename = character(),
    file_size = character(),
    file_url = character(),
    file_class = character(),
    inventory_source = character()
  )
}

# Save combined inventory
write.table(
  file_inventory,
  file.path(output_dir, "all_supplementary_files.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  na = ""
)

# Report inventory results
cat("\nSupplementary inventory results:\n")
cat("Files inventoried:", nrow(file_inventory), "\n")

print(
  table(
    file_inventory$file_class,
    useNA = "ifany"
  )
)


# ------------------------------------------------------------
# 5. SUMMARIZE FILE AVAILABILITY BY STUDY
# ------------------------------------------------------------

file_summary_list <- lapply(gse_list, function(gse) {
  
  dat <- file_inventory[file_inventory$GSE == gse, , drop = FALSE]
  
  classes <- dat$file_class
  
  count_n <- sum(classes == "raw_counts", na.rm = TRUE)
  normalized_n <- sum(classes == "normalized_expression", na.rm = TRUE)
  potential_n <- sum(classes == "potential_expression_matrix", na.rm = TRUE)
  
  tenx_matrix_n <- sum(classes == "10x_matrix_component", na.rm = TRUE)
  tenx_annotation_n <- sum(
    classes == "10x_annotation_component",
    na.rm = TRUE
  )
  
  sequencing_n <- sum(classes == "raw_sequencing", na.rm = TRUE)
  
  matrix_n <- count_n + normalized_n + potential_n + tenx_matrix_n
  
  matrix_names <- dat$filename[
    classes %in% c(
      "raw_counts",
      "normalized_expression",
      "potential_expression_matrix",
      "10x_matrix_component"
    )
  ]
  
  data.frame(
    GSE = gse,
    inventory_found = nrow(dat) > 0,
    supplementary_file_count = nrow(dat),
    raw_count_files = count_n,
    normalized_expression_files = normalized_n,
    potential_matrix_files = potential_n,
    tenx_matrix_components = tenx_matrix_n,
    tenx_annotation_components = tenx_annotation_n,
    raw_sequencing_files = sequencing_n,
    expression_matrix_candidate_count = matrix_n,
    expression_file_names = collapse_values(matrix_names),
    file_classes = collapse_values(classes),
    stringsAsFactors = FALSE
  )
})

file_summary <- do.call(rbind, file_summary_list)


# ------------------------------------------------------------
# 6. READ STUDY-LEVEL METADATA
# ------------------------------------------------------------

study_list <- lapply(gse_list, function(gse) {
  
  path <- file.path(
    study_dir,
    paste0(gse, "_study_metadata.tsv")
  )
  
  dat <- read_tsv(path)
  
  data.frame(
    GSE = gse,
    study_metadata_found = !is.null(dat),
    title = get_field(dat, "title"),
    summary = get_field(dat, "summary"),
    overall_design = get_field(dat, "overall_design"),
    study_type = get_field(dat, "type"),
    organism = get_field(dat, "organism"),
    platform = get_field(dat, "platform_id"),
    stringsAsFactors = FALSE
  )
})

study_summary <- do.call(rbind, study_list)


# ------------------------------------------------------------
# 7. READ AND SUMMARIZE SAMPLE-LEVEL METADATA
# ------------------------------------------------------------

sample_files <- file.path(
  sample_dir,
  paste0(gse_list, "_sample_metadata_long.tsv")
)

sample_list <- lapply(seq_along(gse_list), function(i) {
  
  dat <- read_tsv(sample_files[i])
  
  if (is.null(dat) || nrow(dat) == 0) {
    return(NULL)
  }
  
  dat$GSE <- rep(gse_list[i], nrow(dat))
  dat
})

sample_list <- Filter(Negate(is.null), sample_list)

if (length(sample_list) > 0) {
  sample_metadata <- do.call(rbind, sample_list)
} else {
  sample_metadata <- data.frame(
    GSE = character(),
    accession = character(),
    field = character(),
    value = character()
  )
}

relevant_pattern <- paste(
  "title",
  "source_name",
  "characteristics",
  "age",
  "sex",
  "gender",
  "diagnos",
  "disease",
  "tissue",
  "region",
  "cell",
  "organism",
  "description",
  "donor",
  "subject",
  "individual",
  "patient",
  sep = "|"
)

if (nrow(sample_metadata) > 0 &&
    all(c("field", "value", "accession", "GSE") %in%
        names(sample_metadata))) {
  
  sample_relevant <- sample_metadata[
    grepl(
      relevant_pattern,
      sample_metadata$field,
      ignore.case = TRUE
    ),
    ,
    drop = FALSE
  ]
  
} else {
  sample_relevant <- sample_metadata
}

sample_summary_list <- lapply(gse_list, function(gse) {
  
  dat <- sample_metadata[
    sample_metadata$GSE == gse,
    ,
    drop = FALSE
  ]
  
  relevant <- sample_relevant[
    sample_relevant$GSE == gse,
    ,
    drop = FALSE
  ]
  
  n_samples <- if (
    nrow(dat) > 0 &&
    "accession" %in% names(dat)
  ) {
    length(unique(dat$accession[!is.na(dat$accession)]))
  } else {
    NA_integer_
  }
  
  details <- if (
    nrow(relevant) > 0 &&
    all(c("accession", "field", "value") %in% names(relevant))
  ) {
    paste(
      paste(
        relevant$accession,
        relevant$field,
        relevant$value,
        sep = ": "
      ),
      collapse = " || "
    )
  } else {
    ""
  }
  
  data.frame(
    GSE = gse,
    sample_metadata_found = nrow(dat) > 0,
    metadata_sample_count = n_samples,
    sample_details = details,
    stringsAsFactors = FALSE
  )
})

sample_summary <- do.call(rbind, sample_summary_list)

write.table(
  sample_relevant,
  file.path(output_dir, "sample_metadata_for_review.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 8. COMBINE STUDY, SAMPLE, AND FILE METADATA
# ------------------------------------------------------------

screening <- Reduce(
  function(x, y) merge(x, y, by = "GSE", all.x = TRUE, sort = FALSE),
  list(
    data.frame(GSE = gse_list),
    study_summary,
    sample_summary,
    file_summary
  )
)

# Preserve original accession order.
screening <- screening[
  match(gse_list, screening$GSE),
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# 9. BUILD TEXT FOR EVIDENCE SCREENING
# ------------------------------------------------------------

screening_text <- paste(
  screening$title,
  screening$summary,
  screening$overall_design,
  screening$study_type,
  screening$organism,
  screening$sample_details,
  sep = " "
)

screening_text[is.na(screening_text)] <- ""

# Also keep a combined text field in the output for auditability.
screening$screening_text <- screening_text


# ------------------------------------------------------------
# 10. HUMAN, BRAIN, AND POSTMORTEM EVIDENCE
# ------------------------------------------------------------

screening$human_evidence <- grepl(
  "Homo sapiens|human subject|human donor|human tissue|human brain",
  screening_text,
  ignore.case = TRUE
)

screening$nonhuman_evidence <- grepl(
  "Mus musculus|mouse model|murine|Rattus norvegicus|rat model|zebrafish|Drosophila",
  screening_text,
  ignore.case = TRUE
)

screening$brain_evidence <- grepl(
  "brain|cortex|hippocamp|cerebell|frontal|temporal|parietal|entorhinal|striatum|amygdala|substantia nigra|olfactory bulb|medulla",
  screening_text,
  ignore.case = TRUE
)

screening$postmortem_evidence <- grepl(
  "post.?mortem|autopsy|brain bank|neuropatholog|postmortem tissue",
  screening_text,
  ignore.case = TRUE
)

screening$model_system_evidence <- grepl(
  "iPSC|induced pluripotent|organoid|cell line|cultured cells|in vitro|xenograft|animal model|mouse model|rat model",
  screening_text,
  ignore.case = TRUE
)

# Brain region is extracted as evidence text, not an exclusion criterion.
region_pattern <- paste(
  "cortex|hippocamp|cerebell|frontal|temporal|parietal|entorhinal|striatum|amygdala|substantia nigra|olfactory bulb|medulla",
  collapse = "|"
)

screening$brain_region_evidence <- ifelse(
  screening$brain_evidence,
  stringi::stri_extract_all_regex(
    screening_text,
    paste0("(?i)(", region_pattern, ")")
  ) |>
    lapply(unique) |>
    vapply(collapse_values, character(1)),
  ""
)

# ------------------------------------------------------------
# 11. MODALITY EVIDENCE
# ------------------------------------------------------------

screening$single_cell_evidence <- grepl(
  "single.?cell|scRNA|single.?nucleus|snRNA|nuclei sequencing|10x genomics",
  screening_text,
  ignore.case = TRUE
)

screening$bulk_evidence <- grepl(
  "bulk RNA|bulk sequencing|whole tissue RNA|total tissue RNA",
  screening_text,
  ignore.case = TRUE
)

screening$modality <- ifelse(
  screening$single_cell_evidence & screening$bulk_evidence,
  "Mixed or multiple modalities - verify",
  ifelse(
    screening$single_cell_evidence,
    "Single-cell/single-nucleus",
    ifelse(
      screening$bulk_evidence,
      "Bulk",
      "Unclear - verify"
    )
  )
)


# ------------------------------------------------------------
# 12. ALZHEIMER'S DISEASE AND CONTROL EVIDENCE
# ------------------------------------------------------------

screening$AD_evidence <- grepl(
  "Alzheimer|Alzheimer's|AD patient|AD cases|AD subjects|Braak stage|amyloid.?beta|amyloid pathology",
  screening_text,
  ignore.case = TRUE
)

screening$control_evidence <- grepl(
  "control|cognitively unimpaired|non.?demented|healthy control|normal cognition|no cognitive impairment",
  screening_text,
  ignore.case = TRUE
)


# ------------------------------------------------------------
# 13. AGE, SEX, AND DONOR EVIDENCE
# ------------------------------------------------------------

screening$age_metadata_available <- grepl(
  "age|years old",
  screening$sample_details,
  ignore.case = TRUE
)

screening$sex_metadata_available <- grepl(
  "sex|gender|male|female",
  screening$sample_details,
  ignore.case = TRUE
)

screening$donor_metadata_available <- grepl(
  "donor|subject|individual|patient|participant",
  screening$sample_details,
  ignore.case = TRUE
)


# ------------------------------------------------------------
# 14. EXPRESSION-DATA AVAILABILITY
# ------------------------------------------------------------

screening$has_raw_counts <- screening$raw_count_files > 0

screening$has_normalized_expression <-
  screening$normalized_expression_files > 0

screening$has_potential_matrix <-
  screening$potential_matrix_files > 0

screening$has_10x_components <-
  screening$tenx_matrix_components > 0

screening$has_expression_candidate <-
  screening$expression_matrix_candidate_count > 0

screening$has_raw_sequencing_only <-
  screening$raw_sequencing_files > 0 &
  !screening$has_expression_candidate

screening$expression_data_status <- ifelse(
  screening$has_raw_counts,
  "Raw-count file candidate",
  ifelse(
    screening$has_normalized_expression,
    "Normalized-expression file candidate",
    ifelse(
      screening$has_10x_components,
      "10x matrix component candidate",
      ifelse(
        screening$has_potential_matrix,
        "Potential expression matrix - inspect",
        ifelse(
          screening$has_raw_sequencing_only,
          "Raw sequencing only detected",
          "No expression matrix identified"
        )
      )
    )
  )
)


# ------------------------------------------------------------
# 15. PRELIMINARY SCREENING DECISION
# ------------------------------------------------------------

# INCLUDE means priority for final verification, not confirmed
# eligibility. File contents and study design must still be checked.

screening$screening_decision <- "Investigate"

screening$screening_reason <- "Evidence incomplete or ambiguous"

# Explicit contradictions that support exclusion.
screening$screening_decision[
  screening$nonhuman_evidence &
    !screening$human_evidence
] <- "Exclude"

screening$screening_reason[
  screening$nonhuman_evidence &
    !screening$human_evidence
] <- "Non-human study evidence detected"

# No relevant AD cohort.
screening$screening_decision[
  !screening$AD_evidence &
    screening$study_metadata_found
] <- "Exclude"

screening$screening_reason[
  !screening$AD_evidence &
    screening$study_metadata_found
] <- "No Alzheimer's disease evidence detected"

# Explicitly model-derived studies without postmortem evidence.
screening$screening_decision[
  screening$model_system_evidence &
    !screening$postmortem_evidence
] <- "Exclude"

screening$screening_reason[
  screening$model_system_evidence &
    !screening$postmortem_evidence
] <- "Experimental or model-system evidence without postmortem evidence"

# Raw sequencing only is not usable under the current project constraints.
screening$screening_decision[
  screening$has_raw_sequencing_only
] <- "Exclude"

screening$screening_reason[
  screening$has_raw_sequencing_only
] <- "Only raw sequencing files detected; no usable matrix identified"

# Priority for manual verification: all key evidence present.
priority_include <- (
  screening$human_evidence &
    screening$brain_evidence &
    screening$postmortem_evidence &
    screening$AD_evidence &
    screening$control_evidence &
    screening$has_expression_candidate &
    !screening$model_system_evidence
)

screening$screening_decision[priority_include] <- "Include"

screening$screening_reason[priority_include] <-
  "All key screening indicators detected; verify study design and matrix contents"

# Mixed postmortem and model evidence must be manually resolved.
mixed_source <- (
  screening$postmortem_evidence &
    screening$model_system_evidence
)

screening$screening_decision[mixed_source] <- "Investigate"

screening$screening_reason[mixed_source] <-
  "Both postmortem and model-system evidence detected; resolve sample provenance"

# A study with no expression matrix candidate cannot be included.
screening$screening_decision[
  !screening$has_expression_candidate &
    screening$screening_decision == "Include"
] <- "Investigate"


# ------------------------------------------------------------
# 16. ADD MANUAL VERIFICATION FIELDS
# ------------------------------------------------------------

screening$verified_human <- "Pending"
screening$verified_postmortem <- "Pending"
screening$verified_brain_region <- "Pending"
screening$verified_AD_group <- "Pending"
screening$verified_control_group <- "Pending"
screening$verified_modality <- "Pending"
screening$verified_expression_file <- "Pending"
screening$verified_file_contents <- "Pending"
screening$verified_donor_independence <- "Pending"

screening$final_eligibility <- "Pending manual verification"
screening$manual_review_notes <- ""


# ------------------------------------------------------------
# 17. EXPORT MASTER SCREENING TABLE
# ------------------------------------------------------------

write.table(
  screening,
  file.path(output_dir, "study_screening.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 18. EXPORT EXPRESSION-DATA FILE INVENTORY
# ------------------------------------------------------------

expression_inventory <- file_inventory[
  file_inventory$file_class %in% c(
    "raw_counts",
    "normalized_expression",
    "potential_expression_matrix",
    "10x_matrix_component",
    "10x_annotation_component"
  ),
  ,
  drop = FALSE
]

write.table(
  expression_inventory,
  file.path(output_dir, "expression_matrix_file_candidates.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 19. EXPORT BULK AND SINGLE-CELL CANDIDATES
# ------------------------------------------------------------

candidate_decisions <- c("Include", "Investigate")

bulk_candidates <- screening[
  screening$bulk_evidence &
    screening$screening_decision %in% candidate_decisions,
  ,
  drop = FALSE
]

single_cell_candidates <- screening[
  screening$single_cell_evidence &
    screening$screening_decision %in% candidate_decisions,
  ,
  drop = FALSE
]

write.table(
  bulk_candidates,
  file.path(output_dir, "bulk_candidates.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

write.table(
  single_cell_candidates,
  file.path(output_dir, "single_cell_candidates.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 20. EXPORT STUDIES REQUIRING MANUAL REVIEW
# ------------------------------------------------------------

manual_review <- screening[
  screening$screening_decision == "Investigate",
  ,
  drop = FALSE
]

write.table(
  manual_review,
  file.path(output_dir, "manual_review_queue.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 21. REPORT SCREENING RESULTS
# ------------------------------------------------------------

cat("\n========================================\n")
cat("ALZHEIMER'S GEO SCREENING SUMMARY\n")
cat("========================================\n")

cat("Total studies screened:", nrow(screening), "\n")

cat(
  "Studies with study metadata:",
  sum(screening$study_metadata_found, na.rm = TRUE),
  "\n"
)

cat(
  "Studies with sample metadata:",
  sum(screening$sample_metadata_found, na.rm = TRUE),
  "\n"
)

cat(
  "Studies with supplementary inventories:",
  sum(screening$inventory_found, na.rm = TRUE),
  "\n"
)

cat(
  "Studies with expression matrix candidates:",
  sum(screening$has_expression_candidate, na.rm = TRUE),
  "\n"
)

cat(
  "Raw-count candidates:",
  sum(screening$has_raw_counts, na.rm = TRUE),
  "\n"
)

cat(
  "Normalized-expression candidates:",
  sum(screening$has_normalized_expression, na.rm = TRUE),
  "\n"
)

cat(
  "Potential matrix candidates:",
  sum(screening$has_potential_matrix, na.rm = TRUE),
  "\n"
)

cat(
  "10x matrix component candidates:",
  sum(screening$has_10x_components, na.rm = TRUE),
  "\n"
)

cat(
  "Human evidence:",
  sum(screening$human_evidence, na.rm = TRUE),
  "\n"
)

cat(
  "Brain evidence:",
  sum(screening$brain_evidence, na.rm = TRUE),
  "\n"
)

cat(
  "Postmortem evidence:",
  sum(screening$postmortem_evidence, na.rm = TRUE),
  "\n"
)

cat(
  "AD evidence:",
  sum(screening$AD_evidence, na.rm = TRUE),
  "\n"
)

cat(
  "Control evidence:",
  sum(screening$control_evidence, na.rm = TRUE),
  "\n"
)

cat("\nModality distribution:\n")
print(table(screening$modality, useNA = "ifany"))

cat("\nScreening decisions:\n")
print(table(screening$screening_decision, useNA = "ifany"))

cat("\nBulk candidates:", nrow(bulk_candidates), "\n")
cat("Single-cell/nucleus candidates:", nrow(single_cell_candidates), "\n")
cat("Manual review queue:", nrow(manual_review), "\n")

cat("\nOutput directory:\n", output_dir, "\n")

