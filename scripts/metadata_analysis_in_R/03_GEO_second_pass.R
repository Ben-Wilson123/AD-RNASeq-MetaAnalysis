
# ============================================================
# ALZHEIMER'S GEO META-ANALYSIS
# COMPREHENSIVE SECOND-PASS SCREENING
#
# Universe: 559 GEO studies
# Requirements:
#   - Human postmortem brain tissue
#   - Alzheimer's disease cohort
#   - Appropriate control group
#   - Downloadable, usable expression data
#
# Bulk and single-cell/single-nucleus are evaluated separately.
# Brain region is recorded, NOT used as an exclusion criterion.
#
# IMPORTANT:
# Include = priority for manual eligibility verification.
# No automated decision confirms final eligibility.
#
# Input:
#   GEO_metadata_559/
#   GEO_count_data_screening/
#
# Output:
#   comprehensive_study_review.tsv
#   comprehensive_sample_review.tsv
#   comprehensive_expression_inventory.tsv
#   comprehensive_manual_review_queue.tsv
#   comprehensive_screening_summary.txt
#
# ============================================================


# ------------------------------------------------------------
# 1. DIRECTORIES AND INPUTS
# ------------------------------------------------------------

metadata_dir <- file.path(
  "/Users/illusorymist/Desktop/HDS_Computing_Final",
  "GEO_metadata_559"
)

output_dir <- file.path(
  "/Users/illusorymist/Desktop/HDS_Computing_Final",
  "GEO_count_data_screening"
)

sample_dir <- file.path(metadata_dir, "sample_metadata")

screening_file <- file.path(
  output_dir,
  "study_screening.tsv"
)

inventory_file <- file.path(
  output_dir,
  "all_supplementary_files.tsv"
)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(
  dir.exists(sample_dir),
  file.exists(screening_file),
  file.exists(inventory_file)
)


# ------------------------------------------------------------
# 2. READ THE EXISTING STUDY UNIVERSE
# ------------------------------------------------------------

screening <- read.delim(
  screening_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

screening$GSE <- as.character(screening$GSE)

# Retain the existing screening universe.
# GSE164642 was previously excluded for a technical
# SOFT metadata parsing problem.

gse_list <- unique(
  screening$GSE[
    !is.na(screening$GSE) &
      screening$GSE != "" &
      screening$GSE != "GSE164642"
  ]
)

cat("Studies in screening universe:", length(gse_list), "\n")

stopifnot(length(gse_list) == 559)


# ------------------------------------------------------------
# 3. HELPER FUNCTIONS
# ------------------------------------------------------------

read_tsv <- function(path) {
  
  if (!file.exists(path)) {
    return(NULL)
  }
  
  tryCatch(
    read.delim(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "\""
    ),
    error = function(e) NULL
  )
}


collapse_values <- function(x) {
  
  x <- as.character(x)
  
  x <- unique(
    x[!is.na(x) & nzchar(trimws(x))]
  )
  
  paste(x, collapse = " || ")
}


has_pattern <- function(x, pattern) {
  
  x <- as.character(x)
  
  x[is.na(x)] <- ""
  
  grepl(
    pattern,
    x,
    ignore.case = TRUE,
    perl = TRUE
  )
}


extract_regions <- function(x, pattern) {
  
  x <- as.character(x)
  
  x[is.na(x)] <- ""
  
  matches <- regmatches(
    x,
    gregexpr(
      pattern,
      x,
      ignore.case = TRUE,
      perl = TRUE
    )
  )
  
  collapse_values(
    unlist(matches, use.names = FALSE)
  )
}


# ------------------------------------------------------------
# 4. DEFINE SCREENING PATTERNS
# ------------------------------------------------------------

# Human organism evidence
human_pattern <- paste(
  "Homo sapiens",
  "\\bhuman\\b",
  sep = "|"
)

# Explicit non-human organism evidence
nonhuman_pattern <- paste(
  "Mus musculus",
  "Rattus norvegicus",
  "\\bmouse\\b",
  "\\bmice\\b",
  "\\brat\\b",
  "\\bzebrafish\\b",
  "Drosophila",
  "Caenorhabditis",
  "Macaca",
  "chimpanzee",
  sep = "|"
)

# Brain tissue evidence
brain_pattern <- paste(
  "\\bbrain\\b",
  "\\bcortex\\b",
  "hippocamp",
  "cerebell",
  "frontal",
  "temporal",
  "parietal",
  "entorhinal",
  "striatum",
  "amygdala",
  "substantia nigra",
  "\\bthalam",
  "\\binsula\\b",
  "precuneus",
  "occipital",
  "brainstem",
  "white matter",
  "gray matter",
  "grey matter",
  "olfactory bulb",
  sep = "|"
)

# Postmortem evidence
postmortem_pattern <- paste(
  "post.?mortem",
  "autopsy",
  "brain bank",
  "postmortem tissue",
  "postmortem brain",
  "neuropathological examination",
  sep = "|"
)

# Experimental or model-derived systems
model_pattern <- paste(
  "iPSC",
  "induced pluripotent",
  "pluripotent stem",
  "organoid",
  "cell line",
  "cultured cells",
  "in vitro",
  "xenograft",
  "animal model",
  "mouse model",
  "rat model",
  "immortalized cell",
  "differentiated stem cell",
  sep = "|"
)

# AD evidence
AD_pattern <- paste(
  "Alzheimer",
  "Alzheimer's disease",
  "\\bAD patient",
  "\\bAD cases",
  "\\bAD subjects",
  "Braak stage",
  sep = "|"
)

# Control evidence
# Exclude common experimental controls such as control siRNA.
control_pattern <- paste(
  "cognitively unimpaired",
  "cognitively normal",
  "non.?demented",
  "healthy control",
  "normal control",
  "control subject",
  "control donor",
  "control individual",
  "unaffected control",
  "non.?AD",
  "without Alzheimer's",
  "without dementia",
  "diagnosis.{0,20}control",
  "disease.{0,20}control",
  "\\bcontrol group\\b",
  "\\bcontrol samples?\\b",
  "\\bcontrols\\b",
  sep = "|"
)

# Modality
single_cell_pattern <- paste(
  "single.?cell",
  "scRNA",
  "single.?nucleus",
  "snRNA",
  "nuclei sequencing",
  "single.?nuclei",
  sep = "|"
)

bulk_pattern <- paste(
  "bulk RNA",
  "bulk sequencing",
  "whole tissue RNA",
  "tissue RNA sequencing",
  sep = "|"
)

# Peripheral tissue evidence
peripheral_pattern <- paste(
  "\\bblood\\b",
  "\\bplasma\\b",
  "\\bserum\\b",
  "\\bCSF\\b",
  "cerebrospinal fluid",
  "\\bPBMC",
  "\\bskin\\b",
  "\\bliver\\b",
  "\\bmuscle\\b",
  "\\bcolon\\b",
  "\\bheart\\b",
  sep = "|"
)

# Brain region extraction
region_pattern <- paste(
  "hippocampus",
  "hippocampal",
  "cortex",
  "cerebellum",
  "cerebellar",
  "frontal",
  "temporal",
  "parietal",
  "entorhinal",
  "striatum",
  "amygdala",
  "substantia nigra",
  "thalamus",
  "insula",
  "precuneus",
  "occipital",
  "brainstem",
  "white matter",
  "gray matter",
  "grey matter",
  "olfactory bulb",
  sep = "|"
)


# ------------------------------------------------------------
# 5. READ SAMPLE-LEVEL METADATA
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
  
  required_columns <- c(
    "accession",
    "field",
    "value"
  )
  
  if (!all(required_columns %in% names(dat))) {
    return(NULL)
  }
  
  dat$GSE <- gse_list[i]
  
  dat
})

sample_list <- Filter(
  Negate(is.null),
  sample_list
)

if (length(sample_list) > 0) {
  
  sample_metadata <- do.call(rbind, sample_list)
  
  rownames(sample_metadata) <- NULL
  
} else {
  
  stop("No usable sample metadata files were found.")
}

cat(
  "Studies with sample metadata:",
  length(unique(sample_metadata$GSE)),
  "\n"
)

cat(
  "Unique GSM samples:",
  length(unique(sample_metadata$accession)),
  "\n"
)


# ------------------------------------------------------------
# 6. CREATE ONE RECORD PER GSM SAMPLE
# ------------------------------------------------------------

sample_metadata$accession <- as.character(
  sample_metadata$accession
)

sample_metadata$field <- as.character(
  sample_metadata$field
)

sample_metadata$value <- as.character(
  sample_metadata$value
)

# Preserve individual field/value evidence.
sample_metadata$evidence <- paste(
  sample_metadata$field,
  sample_metadata$value,
  sep = ": "
)

sample_groups <- split(
  sample_metadata,
  interaction(
    sample_metadata$GSE,
    sample_metadata$accession,
    drop = TRUE
  )
)

sample_review <- lapply(sample_groups, function(dat) {
  
  sample_text <- collapse_values(dat$evidence)
  
  sample_values <- collapse_values(dat$value)
  
  # Organism evidence is evaluated separately.
  organism_rows <- dat[
    grepl(
      "organism",
      dat$field,
      ignore.case = TRUE
    ),
  ]
  
  organism_text <- collapse_values(
    organism_rows$value
  )
  
  human_sample <- has_pattern(
    organism_text,
    human_pattern
  )
  
  nonhuman_sample <- has_pattern(
    organism_text,
    nonhuman_pattern
  )
  
  # Individual sample evidence
  brain_sample <- has_pattern(
    sample_text,
    brain_pattern
  )
  
  postmortem_sample <- has_pattern(
    sample_text,
    postmortem_pattern
  )
  
  model_sample <- has_pattern(
    sample_text,
    model_pattern
  )
  
  AD_sample <- has_pattern(
    sample_text,
    AD_pattern
  )
  
  # Avoid treating experimental control siRNA as a
  # cognitively normal or non-AD control group.
  control_text <- gsub(
    "control\\s+(siRNA|shRNA|vector|plasmid)|siRNA\\s+control|scramble\\w*",
    "",
    sample_text,
    ignore.case = TRUE
  )
  
  control_sample <- has_pattern(
    control_text,
    control_pattern
  )
  
  single_cell_sample <- has_pattern(
    sample_text,
    single_cell_pattern
  )
  
  bulk_sample <- has_pattern(
    sample_text,
    bulk_pattern
  )
  
  peripheral_sample <- has_pattern(
    sample_text,
    peripheral_pattern
  )
  
  brain_regions <- extract_regions(
    sample_text,
    region_pattern
  )
  
  data.frame(
    GSE = as.character(dat$GSE[1]),
    GSM = as.character(dat$accession[1]),
    
    organism_text = organism_text,
    
    human_sample = human_sample,
    nonhuman_sample = nonhuman_sample,
    
    brain_sample = brain_sample,
    postmortem_sample = postmortem_sample,
    model_sample = model_sample,
    
    AD_sample = AD_sample,
    control_sample = control_sample,
    
    single_cell_sample = single_cell_sample,
    bulk_sample = bulk_sample,
    
    peripheral_sample = peripheral_sample,
    
    brain_regions = brain_regions,
    
    sample_evidence = sample_text,
    
    stringsAsFactors = FALSE
  )
})

sample_review <- do.call(
  rbind,
  sample_review
)

rownames(sample_review) <- NULL


# ------------------------------------------------------------
# 7. SUMMARIZE SAMPLE EVIDENCE BY GSE
# ------------------------------------------------------------

sample_summary <- lapply(gse_list, function(gse) {
  
  dat <- sample_review[
    sample_review$GSE == gse,
  ]
  
  if (nrow(dat) == 0) {
    
    return(data.frame(
      GSE = gse,
      sample_metadata_found = FALSE,
      metadata_sample_count = 0,
      
      human_sample_count = 0,
      nonhuman_sample_count = 0,
      brain_sample_count = 0,
      postmortem_sample_count = 0,
      model_sample_count = 0,
      
      AD_sample_count = 0,
      control_sample_count = 0,
      
      single_cell_sample_count = 0,
      bulk_sample_count = 0,
      
      peripheral_sample_count = 0,
      
      sample_brain_regions = "",
      sample_evidence_summary = "",
      
      stringsAsFactors = FALSE
    ))
  }
  
  data.frame(
    GSE = gse,
    
    sample_metadata_found = TRUE,
    metadata_sample_count = nrow(dat),
    
    human_sample_count = sum(dat$human_sample),
    nonhuman_sample_count = sum(dat$nonhuman_sample),
    
    brain_sample_count = sum(dat$brain_sample),
    postmortem_sample_count = sum(dat$postmortem_sample),
    model_sample_count = sum(dat$model_sample),
    
    AD_sample_count = sum(dat$AD_sample),
    control_sample_count = sum(dat$control_sample),
    
    single_cell_sample_count = sum(dat$single_cell_sample),
    bulk_sample_count = sum(dat$bulk_sample),
    
    peripheral_sample_count = sum(dat$peripheral_sample),
    
    sample_brain_regions = collapse_values(
      dat$brain_regions
    ),
    
    sample_evidence_summary = collapse_values(
      dat$sample_evidence
    ),
    
    stringsAsFactors = FALSE
  )
})

sample_summary <- do.call(
  rbind,
  sample_summary
)


# ------------------------------------------------------------
# 8. STUDY-LEVEL EVIDENCE
# ------------------------------------------------------------

# Use the existing study screening table.
# Do not re-download or re-extract GEO metadata.

study_review <- screening

study_review$study_text <- paste(
  study_review$title,
  study_review$summary,
  study_review$overall_design,
  study_review$sample_information,
  sep = " "
)

study_review$study_human_evidence <- has_pattern(
  study_review$study_text,
  human_pattern
)

study_review$study_nonhuman_evidence <- has_pattern(
  study_review$study_text,
  nonhuman_pattern
)

study_review$study_brain_evidence <- has_pattern(
  study_review$study_text,
  brain_pattern
)

study_review$study_postmortem_evidence <- has_pattern(
  study_review$study_text,
  postmortem_pattern
)

study_review$study_model_evidence <- has_pattern(
  study_review$study_text,
  model_pattern
)

study_review$study_AD_evidence <- has_pattern(
  study_review$study_text,
  AD_pattern
)

study_review$study_control_evidence <- has_pattern(
  study_review$study_text,
  control_pattern
)

study_review$study_single_cell_evidence <- has_pattern(
  study_review$study_text,
  single_cell_pattern
)

study_review$study_bulk_evidence <- has_pattern(
  study_review$study_text,
  bulk_pattern
)


# ------------------------------------------------------------
# 9. JOIN SAMPLE EVIDENCE TO STUDY EVIDENCE
# ------------------------------------------------------------

# Rename any overlapping columns from the original screening table
overlapping_columns <- intersect(
  setdiff(names(study_review), "GSE"),
  setdiff(names(sample_summary), "GSE")
)

names(study_review)[
  match(overlapping_columns, names(study_review))
] <- paste0(overlapping_columns, "_initial")

# Merge sample-level summaries exactly once
study_review <- merge(
  study_review,
  sample_summary,
  by = "GSE",
  all.x = TRUE,
  sort = FALSE
)


# ------------------------------------------------------------
# 10. COMBINED BIOLOGICAL EVIDENCE FLAGS
# ------------------------------------------------------------

# These flags indicate detected evidence.
# They do NOT independently establish eligibility.

study_review$human_evidence <-
  study_review$human_sample_count > 0 |
  study_review$study_human_evidence

study_review$nonhuman_evidence <-
  study_review$nonhuman_sample_count > 0 |
  study_review$study_nonhuman_evidence

study_review$brain_evidence <-
  study_review$brain_sample_count > 0 |
  study_review$study_brain_evidence

study_review$postmortem_evidence <-
  study_review$postmortem_sample_count > 0 |
  study_review$study_postmortem_evidence

study_review$model_system_evidence <-
  study_review$model_sample_count > 0 |
  study_review$study_model_evidence

study_review$AD_evidence <-
  study_review$AD_sample_count > 0 |
  study_review$study_AD_evidence

study_review$control_evidence <-
  study_review$control_sample_count > 0 |
  study_review$study_control_evidence


# ------------------------------------------------------------
# 11. POSTMORTEM EVIDENCE STATUS
# ------------------------------------------------------------

study_review$postmortem_status <- "Unclear - investigate"

study_review$postmortem_status[
  study_review$postmortem_sample_count > 0
] <- "Sample-level postmortem evidence"

study_review$postmortem_status[
  study_review$postmortem_sample_count == 0 &
    study_review$study_postmortem_evidence
] <- "Study-level evidence only - verify samples"

study_review$postmortem_status[
  study_review$model_system_evidence &
    !study_review$postmortem_evidence
] <- "Model-system evidence - postmortem cohort unconfirmed"

study_review$postmortem_status[
  study_review$postmortem_sample_count > 0 &
    study_review$model_system_evidence
] <- "Mixed postmortem/model evidence - investigate"


# ------------------------------------------------------------
# 12. HUMAN AND BRAIN-TISSUE STATUS
# ------------------------------------------------------------

study_review$tissue_status <- "Unclear - investigate"

study_review$tissue_status[
  study_review$human_sample_count > 0 &
    study_review$brain_sample_count > 0
] <- "Human brain sample evidence"

study_review$tissue_status[
  study_review$study_human_evidence &
    study_review$study_brain_evidence &
    study_review$brain_sample_count == 0
] <- "Study-level human brain evidence only - verify samples"

study_review$tissue_status[
  study_review$nonhuman_sample_count > 0 &
    study_review$human_sample_count == 0
] <- "Non-human sample evidence"

study_review$tissue_status[
  study_review$peripheral_sample_count > 0 &
    study_review$brain_sample_count == 0
] <- "Peripheral tissue evidence - investigate"


# ------------------------------------------------------------
# 13. BRAIN REGION RECORDING
# ------------------------------------------------------------

study_review$brain_region_evidence <- study_review$sample_brain_regions

study_review$brain_region_evidence[
  is.na(study_review$brain_region_evidence)
] <- ""

# Brain regions are descriptive only.
# No region is excluded by this script.


# ------------------------------------------------------------
# 14. MODALITY CLASSIFICATION
# ------------------------------------------------------------

study_review$single_cell_evidence <-
  study_review$single_cell_sample_count > 0 |
  study_review$study_single_cell_evidence

study_review$bulk_evidence <-
  study_review$bulk_sample_count > 0 |
  study_review$study_bulk_evidence

study_review$modality <- "Unclear - verify"

study_review$modality[
  study_review$single_cell_evidence &
    !study_review$bulk_evidence
] <- "Single-cell/single-nucleus"

study_review$modality[
  study_review$bulk_evidence &
    !study_review$single_cell_evidence
] <- "Bulk"

study_review$modality[
  study_review$bulk_evidence &
    study_review$single_cell_evidence
] <- "Mixed or multiple modalities - verify"


# ------------------------------------------------------------
# 15. DIAGNOSIS AND CONTROL GROUP STATUS
# ------------------------------------------------------------

study_review$diagnosis_status <- "Unclear - investigate"

study_review$diagnosis_status[
  study_review$AD_sample_count > 0 &
    study_review$control_sample_count > 0
] <- "AD and control sample evidence"

study_review$diagnosis_status[
  study_review$AD_sample_count > 0 &
    study_review$control_sample_count == 0 &
    study_review$study_control_evidence
] <- "AD samples; study-level control evidence only"

study_review$diagnosis_status[
  study_review$AD_sample_count == 0 &
    study_review$study_AD_evidence
] <- "Study-level AD evidence only - verify samples"


# ------------------------------------------------------------
# 16. AGE AND SEX METADATA
# ------------------------------------------------------------

study_review$age_metadata_available <- FALSE
study_review$sex_metadata_available <- FALSE

for (gse in gse_list) {
  
  rows <- sample_metadata[
    sample_metadata$GSE == gse,
  ]
  
  if (nrow(rows) == 0) next
  
  idx <- which(study_review$GSE == gse)
  
  study_review$age_metadata_available[idx] <-
    any(has_pattern(
      rows$field,
      "age|years"
    ))
  
  study_review$sex_metadata_available[idx] <-
    any(has_pattern(
      rows$field,
      "sex|gender"
    ))
}


# ------------------------------------------------------------
# 17. EXPRESSION FILE INVENTORY
# ------------------------------------------------------------

file_inventory <- read_tsv(inventory_file)

if (is.null(file_inventory) ||
    !all(c("GSE", "filename", "file_class") %in%
         names(file_inventory))) {
  
  stop("Supplementary file inventory is missing required columns.")
}

file_inventory$GSE <- as.character(
  file_inventory$GSE
)

file_inventory$filename <- as.character(
  file_inventory$filename
)

file_inventory$file_class <- as.character(
  file_inventory$file_class
)

# Keep the original inventory classes.
# Do not treat a filename as proof of matrix contents.

expression_classes <- c(
  "raw_counts",
  "normalized_expression",
  "potential_expression_matrix",
  "10x_matrix_component"
)

file_inventory$expression_candidate <-
  file_inventory$file_class %in% expression_classes

file_inventory$raw_sequencing_file <-
  grepl(
    "FASTQ|SRA|BAM|CRAM",
    file_inventory$file_class,
    ignore.case = TRUE
  )

file_inventory$raw_count_file <-
  file_inventory$file_class == "raw_counts"

file_inventory$normalized_file <-
  file_inventory$file_class == "normalized_expression"

file_inventory$potential_matrix_file <-
  file_inventory$file_class == "potential_expression_matrix"

file_inventory$tenx_matrix_file <-
  file_inventory$file_class == "10x_matrix_component"


# ------------------------------------------------------------
# 18. SUMMARIZE EXPRESSION FILES BY GSE
# ------------------------------------------------------------

file_groups <- split(
  file_inventory,
  file_inventory$GSE
)

file_summary_list <- lapply(gse_list, function(gse) {
  
  dat <- file_groups[[gse]]
  
  if (is.null(dat) || nrow(dat) == 0) {
    
    return(data.frame(
      GSE = gse,
      inventory_found = FALSE,
      supplementary_file_count = 0,
      expression_candidate_count = 0,
      raw_count_file_count = 0,
      normalized_file_count = 0,
      potential_matrix_file_count = 0,
      tenx_matrix_file_count = 0,
      raw_sequencing_file_count = 0,
      candidate_filenames = "",
      candidate_file_classes = "",
      stringsAsFactors = FALSE
    ))
  }
  
  candidates <- dat[
    dat$expression_candidate,
  ]
  
  data.frame(
    GSE = gse,
    inventory_found = TRUE,
    supplementary_file_count = nrow(dat),
    
    expression_candidate_count = sum(
      dat$expression_candidate
    ),
    
    raw_count_file_count = sum(
      dat$raw_count_file
    ),
    
    normalized_file_count = sum(
      dat$normalized_file
    ),
    
    potential_matrix_file_count = sum(
      dat$potential_matrix_file
    ),
    
    tenx_matrix_file_count = sum(
      dat$tenx_matrix_file
    ),
    
    raw_sequencing_file_count = sum(
      dat$raw_sequencing_file
    ),
    
    candidate_filenames = collapse_values(
      candidates$filename
    ),
    
    candidate_file_classes = collapse_values(
      candidates$file_class
    ),
    
    stringsAsFactors = FALSE
  )
})

file_summary <- do.call(
  rbind,
  file_summary_list
)


# ------------------------------------------------------------
# 19. JOIN EXPRESSION FILE EVIDENCE
# ------------------------------------------------------------

study_review <- merge(
  study_review,
  file_summary,
  by = "GSE",
  all.x = TRUE,
  sort = FALSE
)

study_review$has_expression_candidate <-
  study_review$expression_candidate_count > 0

study_review$has_raw_counts <-
  study_review$raw_count_file_count > 0

study_review$has_normalized_expression <-
  study_review$normalized_file_count > 0

study_review$has_potential_matrix <-
  study_review$potential_matrix_file_count > 0

study_review$has_10x_matrix <-
  study_review$tenx_matrix_file_count > 0

study_review$has_raw_sequencing_only <-
  study_review$raw_sequencing_file_count > 0 &
  !study_review$has_expression_candidate


# ------------------------------------------------------------
# 20. PRELIMINARY ELIGIBILITY DECISION
# ------------------------------------------------------------

# Strictly separate positive evidence from missing evidence.
# Absence of a keyword is NOT automatically proof of exclusion.

study_review$screening_decision <- "Investigate"

study_review$screening_reason <- "Insufficient or ambiguous evidence"

# High-priority candidates:
# Sample-level human, brain, postmortem, AD, and control evidence,
# plus at least one expression-file candidate.

priority_include <-
  study_review$human_sample_count > 0 &
  study_review$brain_sample_count > 0 &
  study_review$postmortem_sample_count > 0 &
  study_review$AD_sample_count > 0 &
  study_review$control_sample_count > 0 &
  study_review$has_expression_candidate

study_review$screening_decision[
  priority_include
] <- "Include"

study_review$screening_reason[
  priority_include
] <- "Sample-level biological evidence and expression-file candidate detected; verify files and eligibility manually"


# Explicit non-human-only studies
exclude_nonhuman <-
  study_review$nonhuman_sample_count > 0 &
  study_review$human_sample_count == 0 &
  study_review$sample_metadata_found

study_review$screening_decision[
  exclude_nonhuman
] <- "Exclude"

study_review$screening_reason[
  exclude_nonhuman
] <- "Sample metadata indicates non-human samples only"


# Clear experimental models without postmortem sample evidence
exclude_model_only <-
  study_review$model_sample_count > 0 &
  study_review$postmortem_sample_count == 0 &
  study_review$human_sample_count > 0 &
  study_review$brain_sample_count == 0

study_review$screening_decision[
  exclude_model_only
] <- "Exclude"

study_review$screening_reason[
  exclude_model_only
] <- "Sample metadata indicates experimental/model system without human brain tissue evidence"


# Clear non-brain sample studies with peripheral tissue evidence
exclude_peripheral <-
  study_review$peripheral_sample_count > 0 &
  study_review$brain_sample_count == 0 &
  study_review$sample_metadata_found

study_review$screening_decision[
  exclude_peripheral
] <- "Exclude"

study_review$screening_reason[
  exclude_peripheral
] <- "Sample metadata indicates peripheral tissue without brain tissue evidence"


# No AD evidence at study or sample level
exclude_no_AD <-
  !study_review$AD_evidence &
  study_review$sample_metadata_found

study_review$screening_decision[
  exclude_no_AD
] <- "Exclude"

study_review$screening_reason[
  exclude_no_AD
] <- "No Alzheimer's disease evidence detected in study or sample metadata"


# Missing sample metadata always requires investigation
study_review$screening_decision[
  !study_review$sample_metadata_found
] <- "Investigate"

study_review$screening_reason[
  !study_review$sample_metadata_found
] <- "Sample metadata unavailable; biological eligibility cannot be established"


# No expression candidate: do not automatically exclude if
# the inventory is incomplete or files may be hosted elsewhere.
study_review$screening_decision[
  study_review$screening_decision == "Include" &
    !study_review$has_expression_candidate
] <- "Investigate"


# ------------------------------------------------------------
# 21. ADD MANUAL VERIFICATION COLUMNS
# ------------------------------------------------------------

study_review$review_modality <- "Pending"
study_review$review_tissue <- "Pending"
study_review$review_postmortem_source <- "Pending"
study_review$review_diagnosis_groups <- "Pending"
study_review$review_age_sex <- "Pending"
study_review$review_donor_independence <- "Pending"
study_review$review_expression_file_contents <- "Pending"
study_review$review_normalization_method <- "Pending"
study_review$review_final_decision <- "Pending"
study_review$review_notes <- ""


# ------------------------------------------------------------
# 22. CREATE MANUAL REVIEW QUEUE
# ------------------------------------------------------------

manual_review_queue <- study_review[
  study_review$screening_decision != "Exclude",
]

manual_review_queue <- manual_review_queue[
  order(
    match(
      manual_review_queue$screening_decision,
      c("Include", "Investigate")
    )
  ),
]


# ------------------------------------------------------------
# 23. SAVE OUTPUTS
# ------------------------------------------------------------

write.table(
  study_review,
  file.path(
    output_dir,
    "comprehensive_study_review.tsv"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

write.table(
  sample_review,
  file.path(
    output_dir,
    "comprehensive_sample_review.tsv"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

write.table(
  file_inventory,
  file.path(
    output_dir,
    "comprehensive_expression_inventory.tsv"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)

write.table(
  manual_review_queue,
  file.path(
    output_dir,
    "comprehensive_manual_review_queue.tsv"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = TRUE,
  na = ""
)


# ------------------------------------------------------------
# 24. SCREENING SUMMARY
# ------------------------------------------------------------

summary_file <- file.path(
  output_dir,
  "comprehensive_screening_summary.txt"
)

sink(summary_file)

cat("============================================\n")
cat("COMPREHENSIVE GEO SECOND-PASS SCREENING\n")
cat("============================================\n\n")

cat("Study universe:", length(gse_list), "\n")
cat("Studies reviewed:", nrow(study_review), "\n")

cat(
  "Studies with sample metadata:",
  sum(study_review$sample_metadata_found),
  "\n"
)

cat(
  "Unique GSM samples:",
  nrow(sample_review),
  "\n\n"
)

cat("BIOLOGICAL EVIDENCE\n")
cat("--------------------------------------------\n")

cat(
  "Human sample evidence:",
  sum(study_review$human_sample_count > 0),
  "\n"
)

cat(
  "Brain sample evidence:",
  sum(study_review$brain_sample_count > 0),
  "\n"
)

cat(
  "Postmortem sample evidence:",
  sum(study_review$postmortem_sample_count > 0),
  "\n"
)

cat(
  "Model-system sample evidence:",
  sum(study_review$model_sample_count > 0),
  "\n"
)

cat(
  "AD sample evidence:",
  sum(study_review$AD_sample_count > 0),
  "\n"
)

cat(
  "Control sample evidence:",
  sum(study_review$control_sample_count > 0),
  "\n\n"
)

cat("MODALITY\n")
cat("--------------------------------------------\n")

print(table(
  study_review$modality,
  useNA = "ifany"
))

cat("\nEXPRESSION FILE EVIDENCE\n")
cat("--------------------------------------------\n")

cat(
  "Studies with expression candidates:",
  sum(study_review$has_expression_candidate),
  "\n"
)

cat(
  "Studies with raw-count candidates:",
  sum(study_review$has_raw_counts),
  "\n"
)

cat(
  "Studies with normalized-expression candidates:",
  sum(study_review$has_normalized_expression),
  "\n"
)

cat(
  "Studies with potential matrices:",
  sum(study_review$has_potential_matrix),
  "\n"
)

cat(
  "Studies with 10x matrix components:",
  sum(study_review$has_10x_matrix),
  "\n\n"
)

cat("PRELIMINARY DECISIONS\n")
cat("--------------------------------------------\n")

print(table(
  study_review$screening_decision,
  useNA = "ifany"
))

cat("\nPOSTMORTEM STATUS\n")
cat("--------------------------------------------\n")

print(table(
  study_review$postmortem_status,
  useNA = "ifany"
))

cat("\nOUTPUT DIRECTORY\n")
cat(output_dir, "\n")

sink()


# ------------------------------------------------------------
# 25. PRINT SUMMARY TO R CONSOLE
# ------------------------------------------------------------

cat("\n============================================\n")
cat("COMPREHENSIVE SCREENING COMPLETE\n")
cat("============================================\n")

cat("Studies reviewed:", nrow(study_review), "\n")
cat("Samples reviewed:", nrow(sample_review), "\n")

cat("\nPreliminary decisions:\n")
print(table(
  study_review$screening_decision,
  useNA = "ifany"
))

cat("\nModality:\n")
print(table(
  study_review$modality,
  useNA = "ifany"
))

cat("\nSaved files:\n")
cat("1. comprehensive_study_review.tsv\n")
cat("2. comprehensive_sample_review.tsv\n")
cat("3. comprehensive_expression_inventory.tsv\n")
cat("4. comprehensive_manual_review_queue.tsv\n")
cat("5. comprehensive_screening_summary.txt\n")

cat("\nOutput directory:\n")
cat(output_dir, "\n")
