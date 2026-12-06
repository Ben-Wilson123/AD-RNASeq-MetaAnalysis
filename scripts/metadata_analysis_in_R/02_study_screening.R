
# ============================================================
# SCRIPT 02: GEO STUDY-LEVEL SCREENING TABLE
#
# Input:
#   metadata/gds_result.txt
#
# Output:
#   metadata/GEO_metadata_559_clean/study_screening.tsv
#
# Purpose:
#   Parse the existing GEO search results into one compact
#   study-level table. No GEO downloads are performed.
#
# ============================================================


# ------------------------------------------------------------
# 1. PROJECT PATHS
# ------------------------------------------------------------

input_file <- file.path(
  "metadata",
  "gds_result.txt"
)

output_dir <- file.path(
  "metadata",
  "GEO_metadata_559_clean"
)

output_file <- file.path(
  output_dir,
  "study_screening.tsv"
)


# ------------------------------------------------------------
# 2. CHECK INPUTS
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ",
    input_file,
    "\nRun this script from the project root."
  )
}

if (!dir.exists(output_dir)) {
  dir.create(
    output_dir,
    recursive = TRUE
  )
}


# ------------------------------------------------------------
# 3. READ GEO SEARCH RESULTS
# ------------------------------------------------------------

cat("Reading GEO search results...\n")

geo_lines <- readLines(
  input_file,
  warn = FALSE,
  encoding = "UTF-8"
)

cat(
  "Lines read:",
  length(geo_lines),
  "\n"
)


# ------------------------------------------------------------
# 4. IDENTIFY STUDY RECORDS
# ------------------------------------------------------------

accession_positions <- grep(
  "^Series[[:space:]]+Accession:",
  geo_lines
)

if (length(accession_positions) == 0) {
  stop("No GEO Series accession records were detected.")
}

cat(
  "Study records detected:",
  length(accession_positions),
  "\n"
)


# ------------------------------------------------------------
# 5. HELPER FUNCTIONS
# ------------------------------------------------------------

clean_text <- function(x) {

  if (length(x) == 0 || all(is.na(x))) {
    return(NA_character_)
  }

  x <- paste(x, collapse = " ")

  x <- gsub(
    "[[:space:]]+",
    " ",
    x
  )

  x <- trimws(x)

  if (nchar(x) == 0) {
    return(NA_character_)
  }

  x
}


extract_field <- function(block, pattern) {

  matching_lines <- grep(
    pattern,
    block,
    value = TRUE,
    perl = TRUE,
    ignore.case = TRUE
  )

  if (length(matching_lines) == 0) {
    return(NA_character_)
  }

  value <- sub(
    pattern,
    "",
    matching_lines[1],
    perl = TRUE,
    ignore.case = TRUE
  )

  clean_text(value)
}


extract_accession <- function(block) {

  accession_line <- grep(
    "^Series[[:space:]]+Accession:",
    block,
    value = TRUE
  )

  if (length(accession_line) == 0) {
    return(NA_character_)
  }

  match <- regmatches(
    accession_line[1],
    regexpr("GSE[0-9]+", accession_line[1])
  )

  if (length(match) == 0) {
    return(NA_character_)
  }

  match
}


extract_summary <- function(block) {

  if (length(block) < 2) {
    return(NA_character_)
  }

  # Identify the beginning of structured metadata.
  metadata_positions <- grep(
    "^\\s*(Organism|Type|Types|Platform|Platforms|FTP download|SRA Run Selector|Series[[:space:]]+Accession):",
    block,
    perl = TRUE,
    ignore.case = TRUE
  )

  if (length(metadata_positions) == 0) {
    summary_lines <- block[-1]
  } else {

    first_metadata <- min(metadata_positions)

    if (first_metadata <= 2) {
      return(NA_character_)
    }

    summary_lines <- block[2:(first_metadata - 1)]
  }

  summary <- clean_text(summary_lines)

  if (is.na(summary)) {
    return(NA_character_)
  }

  # Remove GEO's submitter-supplied label.
  summary <- sub(
    "^\\(Submitter supplied\\)\\s*",
    "",
    summary
  )

  trimws(summary)
}


extract_platforms <- function(platform_line) {

  if (is.na(platform_line)) {
    return(NA_character_)
  }

  platforms <- regmatches(
    platform_line,
    gregexpr("GPL[0-9]+", platform_line)
  )[[1]]

  if (length(platforms) == 0) {
    return(NA_character_)
  }

  paste(
    unique(platforms),
    collapse = ";"
  )
}


extract_sample_count <- function(platform_line) {

  if (is.na(platform_line)) {
    return(NA_integer_)
  }

  match <- regmatches(
    platform_line,
    regexpr(
      "[0-9]+(?=\\s+Samples?)",
      platform_line,
      perl = TRUE
    )
  )

  if (length(match) == 0 || length(match) == 0) {
    return(NA_integer_)
  }

  as.integer(match)
}


extract_ftp <- function(ftp_line) {

  if (is.na(ftp_line)) {
    return(NA_character_)
  }

  match <- regmatches(
    ftp_line,
    regexpr(
      "ftp://[^[:space:]]+",
      ftp_line
    )
  )

  if (length(match) == 0) {
    return(NA_character_)
  }

  match
}


# ------------------------------------------------------------
# 6. PARSE EACH STUDY
# ------------------------------------------------------------

cat("Parsing study records...\n")

study_records <- vector(
  "list",
  length(accession_positions)
)

for (i in seq_along(accession_positions)) {

  end_position <- accession_positions[i]

  if (i == 1) {
    start_position <- 1
  } else {
    start_position <- accession_positions[i - 1] + 1
  }

  block <- geo_lines[
  start_position:end_position
]

# Remove blank lines surrounding each record.
block <- block[
  nzchar(trimws(block))
]

  # Study title
  title <- if (length(block) > 0) {

    sub(
      "^\\s*[0-9]+\\.\\s*",
      "",
      block[1]
    )

  } else {
    NA_character_
  }

  title <- clean_text(title)

  # Study-level metadata
  organism <- extract_field(
    block,
    "^\\s*Organism:\\s*"
  )

  experiment_type <- extract_field(
    block,
    "^\\s*Type[s]?:\\s*"
  )

  platform_line <- extract_field(
    block,
    "^\\s*Platforms?:\\s*"
  )

  ftp_line <- extract_field(
    block,
    "^\\s*FTP download:\\s*"
  )

  # Description
  summary <- extract_summary(block)

  # Accession
  accession <- extract_accession(block)

  # Platform accessions
  platforms <- extract_platforms(platform_line)

  # Number of samples
  sample_count <- extract_sample_count(
    platform_line
  )

  # FTP directory
  ftp_directory <- extract_ftp(ftp_line)

  # Record whether the description appears truncated.
  summary_truncated <- if (is.na(summary)) {
    NA
  } else {
    grepl(
      "more\\.\\.\\.$",
      summary
    )
  }

  study_records[[i]] <- data.frame(
    record_number = i,
    GSE = accession,
    title = title,
    summary = summary,
    organism = organism,
    experiment_type = experiment_type,
    platforms = platforms,
    sample_count = sample_count,
    ftp_directory = ftp_directory,
    summary_truncated = summary_truncated,
    stringsAsFactors = FALSE
  )

  if (i %% 50 == 0) {
    cat(
      "Parsed",
      i,
      "of",
      length(accession_positions),
      "studies\n"
    )
  }
}


# ------------------------------------------------------------
# 7. COMBINE STUDY RECORDS
# ------------------------------------------------------------

study_screening <- do.call(
  rbind,
  study_records
)

rownames(study_screening) <- NULL


# ------------------------------------------------------------
# 8. CHECK EXTRACTION QUALITY
# ------------------------------------------------------------

cat("\nChecking extracted records...\n")

cat(
  "Total records:",
  nrow(study_screening),
  "\n"
)

cat(
  "Unique accessions:",
  length(unique(study_screening$GSE)),
  "\n"
)

cat(
  "Missing accessions:",
  sum(is.na(study_screening$GSE)),
  "\n"
)

cat(
  "Missing titles:",
  sum(is.na(study_screening$title)),
  "\n"
)

cat(
  "Missing organisms:",
  sum(is.na(study_screening$organism)),
  "\n"
)

cat(
  "Missing experiment types:",
  sum(is.na(study_screening$experiment_type)),
  "\n"
)

cat(
  "Missing FTP directories:",
  sum(is.na(study_screening$ftp_directory)),
  "\n"
)


# ------------------------------------------------------------
# 9. WRITE OUTPUT
# ------------------------------------------------------------

write.table(
  study_screening,
  file = output_file,
  sep = "\t",
  quote = TRUE,
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)

cat("\nStudy screening table saved:\n")
cat(output_file, "\n")


# ------------------------------------------------------------
# 10. EXTRACTION SUMMARY
# ------------------------------------------------------------

summary_file <- file.path(
  output_dir,
  "study_screening_summary.txt"
)

summary_lines <- c(
  "GEO STUDY-LEVEL SCREENING EXTRACTION",
  "",
  paste("Input file:", input_file),
  paste("Output file:", output_file),
  "",
  paste("Records extracted:", nrow(study_screening)),
  paste("Unique accessions:", length(unique(study_screening$GSE))),
  paste("Missing accessions:", sum(is.na(study_screening$GSE))),
  paste("Missing titles:", sum(is.na(study_screening$title))),
  paste("Missing organisms:", sum(is.na(study_screening$organism))),
  paste("Missing experiment types:", sum(is.na(study_screening$experiment_type))),
  paste("Missing FTP directories:", sum(is.na(study_screening$ftp_directory))),
  paste("Descriptions marked truncated:", sum(study_screening$summary_truncated %in% TRUE)),
  "",
  paste("Extraction date:", Sys.Date())
)

writeLines(
  summary_lines,
  summary_file
)

cat("\nExtraction complete.\n")
