
# ============================================================
# SCRIPT 01: ALZHEIMER'S DISEASE GEO METADATA EXTRACTION
#
# Input:
#   metadata/gds_results.txt
#
# Output:
#   metadata/GEO_metadata_559_clean/
#
#   accession_list.tsv
#   study_metadata.tsv
#   sample_metadata.tsv
#   supplementary_inventory.tsv
#   extraction_summary.tsv
#   logs/progress.tsv
#   logs/errors.txt
#   logs/session_info.txt
#
# DOES NOT intentionally download:
#   - SRA / FASTQ files
#   - GEO supplementary expression files
#   - Series Matrix expression data
#
# FEATURES:
#   - Processes one GSE at a time
#   - Preserves original GEO annotations
#   - One row per GSM-field-value in sample metadata
#   - Consolidated outputs
#   - Resumable
#   - Replaces existing rows for a GSE on rerun
#   - Initial three-study test
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  BiocManager::install(
    "GEOquery",
    ask = FALSE,
    update = FALSE
  )
}

library(GEOquery)

options(timeout = 600)


# ============================================================
# 2. PROJECT SETTINGS
# ============================================================

input_file <- file.path(
  "metadata",
  "gds_result.txt"
)

output_dir <- file.path(
  "metadata",
  "GEO_metadata_559_clean"
)

EXPECTED_N <- 559

# Initial test mode.
# Change to FALSE after verifying test outputs.

TEST_MODE <- FALSE

TEST_ACCESSIONS <- c(
  "GSE159699",
  "GSE163877",
  "GSE184942"
)

GET_SUPPLEMENTARY_INVENTORY <- TRUE

PAUSE_SECONDS <- 0.5


# ============================================================
# 3. DIRECTORIES
# ============================================================

log_dir <- file.path(
  output_dir,
  "logs"
)

dir.create(
  log_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 4. READ GEO ACCESSIONS
# ============================================================

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ",
    input_file,
    "\nRun this script from the project root."
  )
}

input_lines <- readLines(
  input_file,
  warn = FALSE,
  encoding = "UTF-8"
)

matches <- regmatches(
  input_lines,
  regexec(
    "Series\\s+Accession:\\s*(GSE[0-9]+)",
    input_lines,
    perl = TRUE
  )
)

accessions <- vapply(
  matches,
  function(x) {
    if (length(x) >= 2) x[2] else NA_character_
  },
  character(1)
)

accessions <- unique(
  na.omit(accessions)
)

if (length(accessions) == 0) {
  stop("No GEO Series accessions found.")
}

message(
  "Unique GEO accessions found: ",
  length(accessions)
)

if (length(accessions) != EXPECTED_N) {
  warning(
    "Expected ",
    EXPECTED_N,
    " accessions but found ",
    length(accessions)
  )
}

accession_table <- data.frame(
  search_rank = seq_along(accessions),
  GSE = accessions
)

write.table(
  accession_table,
  file.path(output_dir, "accession_list.tsv"),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

if (TEST_MODE) {

  missing_tests <- setdiff(
    TEST_ACCESSIONS,
    accessions
  )

  if (length(missing_tests) > 0) {
    stop(
      "Test accessions missing from input: ",
      paste(missing_tests, collapse = ", ")
    )
  }

  accessions_to_process <- TEST_ACCESSIONS

} else {

  accessions_to_process <- accessions

}

message(
  "Accessions selected for processing: ",
  length(accessions_to_process)
)


# ============================================================
# 5. HELPER: READ EXISTING TSV
# ============================================================

read_existing_tsv <- function(filename) {

  if (!file.exists(filename)) {
    return(NULL)
  }

  read.delim(
    filename,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "\"",
    na.strings = character()
  )

}


# ============================================================
# 6. HELPER: WRITE CONSOLIDATED TSV
# ============================================================

write_consolidated_tsv <- function(
    new_data,
    filename,
    key_column = "GSE"
) {

  if (is.null(new_data) || nrow(new_data) == 0) {
    return(invisible(NULL))
  }

  existing <- read_existing_tsv(filename)

  if (!is.null(existing) && nrow(existing) > 0) {

    existing <- existing[
      !existing[[key_column]] %in%
        new_data[[key_column]],
      ,
      drop = FALSE
    ]

    combined <- rbind(
      existing,
      new_data
    )

  } else {

    combined <- new_data

  }

  write.table(
    combined,
    file = filename,
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    col.names = TRUE,
    na = "",
    fileEncoding = "UTF-8"
  )

  invisible(NULL)

}


# ============================================================
# 7. PARSE GEO SOFT METADATA
# ============================================================

parse_soft_metadata <- function(soft_path) {

  if (grepl("\\.gz$", soft_path, ignore.case = TRUE)) {
    con <- gzfile(soft_path, open = "rt")
  } else {
    con <- file(soft_path, open = "rt")
  }

  on.exit(close(con))

  current_entity <- NA_character_
  current_accession <- NA_character_

  in_table <- FALSE

  records <- list()
  record_count <- 0L

  repeat {

    line <- readLines(
      con,
      n = 1,
      warn = FALSE
    )

    if (length(line) == 0) break

    # Skip SOFT data tables.

    if (grepl(
      "^!.*_table_begin\\s*$",
      line,
      ignore.case = TRUE
    )) {
      in_table <- TRUE
      next
    }

    if (grepl(
      "^!.*_table_end\\s*$",
      line,
      ignore.case = TRUE
    )) {
      in_table <- FALSE
      next
    }

    if (in_table) next

    # Identify GEO entity.

    entity_match <- regmatches(
      line,
      regexec(
        "^\\^(SERIES|SAMPLE|PLATFORM)\\s*=\\s*(\\S+)",
        line,
        ignore.case = TRUE
      )
    )[[1]]

    if (length(entity_match) >= 3) {

      current_entity <- toupper(entity_match[2])
      current_accession <- entity_match[3]

      next

    }

    if (!startsWith(line, "!")) next

    delimiter <- regexpr(
      " = ",
      line,
      fixed = TRUE
    )

    if (delimiter < 0) next

    key <- substr(
      line,
      2,
      delimiter - 1
    )

    value <- substr(
      line,
      delimiter + 3,
      nchar(line)
    )

    key_match <- regmatches(
      key,
      regexec(
        "^(Series|Sample|Platform)_(.+)$",
        key,
        ignore.case = TRUE
      )
    )[[1]]

    if (length(key_match) < 3) next

    key_entity <- toupper(key_match[2])
    field_name <- key_match[3]

    if (
      is.na(current_entity) ||
      current_entity != key_entity
    ) next

    record_count <- record_count + 1L

    records[[record_count]] <- data.frame(
      entity = current_entity,
      accession = current_accession,
      field = field_name,
      value = value,
      stringsAsFactors = FALSE
    )

  }

  if (length(records) == 0) {

    return(
      data.frame(
        entity = character(),
        accession = character(),
        field = character(),
        value = character()
      )
    )

  }

  result <- do.call(
    rbind,
    records
  )

  rownames(result) <- NULL

  result

}


# ============================================================
# 8. STUDY SUMMARY
# ============================================================

make_study_summary <- function(metadata, gse_id) {

  get_field <- function(field) {

    values <- metadata$value[
      metadata$entity == "SERIES" &
        metadata$field == field
    ]

    if (length(values) == 0) {
      return(NA_character_)
    }

    paste(
      unique(values),
      collapse = " || "
    )

  }

  samples <- unique(
    metadata$accession[
      metadata$entity == "SAMPLE"
    ]
  )

  platforms <- unique(
    metadata$accession[
      metadata$entity == "PLATFORM"
    ]
  )

  organisms <- unique(
    metadata$value[
      metadata$entity == "SAMPLE" &
        metadata$field == "organism_ch1"
    ]
  )

  organisms <- organisms[
    !is.na(organisms) &
      organisms != ""
  ]

  data.frame(
    GSE = gse_id,
    title = get_field("title"),
    summary = get_field("summary"),
    overall_design = get_field("overall_design"),
    type = get_field("type"),
    submission_date = get_field("submission_date"),
    last_update_date = get_field("last_update_date"),
    pubmed_id = get_field("pubmed_id"),
    contact_institute = get_field("contact_institute"),
    organisms = paste(
      organisms,
      collapse = " || "
    ),
    number_of_samples = length(samples),
    number_of_platforms = length(platforms),
    platform_accessions = paste(
      platforms,
      collapse = " || "
    ),
    stringsAsFactors = FALSE
  )

}


# ============================================================
# 9. SAMPLE METADATA: LONG FORMAT
# ============================================================

make_sample_long <- function(sample_metadata, gse_id) {

  if (nrow(sample_metadata) == 0) {
    return(data.frame())
  }

  result <- sample_metadata[
    ,
    c("accession", "field", "value"),
    drop = FALSE
  ]

  names(result)[
    names(result) == "accession"
  ] <- "GSM"

  result$GSE <- gse_id

  result <- result[
    ,
    c("GSE", "GSM", "field", "value"),
    drop = FALSE
  ]

  rownames(result) <- NULL

  result

}


# ============================================================
# 10. PROGRESS AND ERROR LOGGING
# ============================================================

progress_file <- file.path(
  log_dir,
  "progress.tsv"
)

error_file <- file.path(
  log_dir,
  "errors.txt"
)

get_completed_accessions <- function() {

  progress <- read_existing_tsv(
    progress_file
  )

  if (is.null(progress) || nrow(progress) == 0) {
    return(character())
  }

  unique(
    progress$GSE[
      progress$status == "Completed"
    ]
  )

}


log_progress <- function(
    gse_id,
    status,
    samples = NA_integer_,
    note = ""
) {

  entry <- data.frame(
    GSE = gse_id,
    status = status,
    samples = samples,
    timestamp = as.character(Sys.time()),
    note = note,
    stringsAsFactors = FALSE
  )

  # Keep only the latest status per GSE.

  existing <- read_existing_tsv(
    progress_file
  )

  if (!is.null(existing) && nrow(existing) > 0) {

    existing <- existing[
      existing$GSE != gse_id,
      ,
      drop = FALSE
    ]

    entry <- rbind(
      existing,
      entry
    )

  }

  write.table(
    entry,
    file = progress_file,
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
  )

}


log_error <- function(gse_id, message) {

  cat(
    format(Sys.time()),
    "\t",
    gse_id,
    "\t",
    message,
    "\n",
    file = error_file,
    append = TRUE
  )

}


# ============================================================
# 11. EXTRACT ONE GEO STUDY
# ============================================================

extract_one_gse <- function(gse_id) {

  message("\nProcessing: ", gse_id)

  cache_dir <- file.path(
    tempdir(),
    "GEO_metadata_SOFT"
  )

  dir.create(
    cache_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Download SOFT record.
  # Parser retains metadata and skips data tables.

  soft_path <- GEOquery::getGEOfile(
    GEO = gse_id,
    destdir = cache_dir,
    amount = "full"
  )

  if (
    is.null(soft_path) ||
    !file.exists(soft_path)
  ) {
    stop("SOFT download failed.")
  }

  on.exit(
    unlink(soft_path),
    add = TRUE
  )

  metadata <- parse_soft_metadata(
    soft_path
  )

  if (nrow(metadata) == 0) {
    stop("No metadata could be parsed.")
  }

  # Separate metadata entities.

  series_metadata <- metadata[
    metadata$entity == "SERIES",
    ,
    drop = FALSE
  ]

  sample_metadata <- metadata[
    metadata$entity == "SAMPLE",
    ,
    drop = FALSE
  ]

  platform_metadata <- metadata[
    metadata$entity == "PLATFORM",
    ,
    drop = FALSE
  ]

  # Study summary.

  study_summary <- make_study_summary(
    metadata,
    gse_id
  )

  # Long-format sample annotations.

  sample_long <- make_sample_long(
    sample_metadata,
    gse_id
  )

  # Supplementary inventory.

  supplementary_table <- data.frame()

  if (GET_SUPPLEMENTARY_INVENTORY) {

    supplementary <- tryCatch(

      GEOquery::getGEOSuppFiles(
        GEO = gse_id,
        fetch_files = FALSE
      ),

      error = function(e) {

        log_error(
          gse_id,
          paste(
            "Supplementary inventory failed:",
            e$message
          )
        )

        NULL

      }

    )

    if (!is.null(supplementary)) {

      supplementary_table <- as.data.frame(
        supplementary,
        stringsAsFactors = FALSE
      )

      supplementary_table$filename <- rownames(
        supplementary_table
      )

      rownames(supplementary_table) <- NULL

      supplementary_table$GSE <- gse_id

      supplementary_table <- supplementary_table[
        ,
        c(
          "GSE",
          "filename",
          setdiff(
            names(supplementary_table),
            c("GSE", "filename")
          )
        ),
        drop = FALSE
      ]

    }

  }

  # Write consolidated outputs.
  # Existing rows for this GSE are replaced.

  write_consolidated_tsv(
    study_summary,
    file.path(output_dir, "study_metadata.tsv")
  )

  if (nrow(sample_long) > 0) {

    write_consolidated_tsv(
      sample_long,
      file.path(output_dir, "sample_metadata.tsv")
    )

  }

  # Also replace prior inventory rows, including when
  # the latest inventory is empty.

  inventory_file <- file.path(
    output_dir,
    "supplementary_inventory.tsv"
  )

  existing_inventory <- read_existing_tsv(
    inventory_file
  )

  if (!is.null(existing_inventory)) {

    existing_inventory <- existing_inventory[
      existing_inventory$GSE != gse_id,
      ,
      drop = FALSE
    ]

    if (nrow(supplementary_table) > 0) {

      supplementary_table <- rbind(
        existing_inventory,
        supplementary_table
      )

    } else {

      supplementary_table <- existing_inventory

    }

  }

  if (
    nrow(supplementary_table) > 0 ||
    file.exists(inventory_file)
  ) {

    write.table(
      supplementary_table,
      inventory_file,
      sep = "\t",
      quote = TRUE,
      row.names = FALSE,
      col.names = TRUE,
      na = "",
      fileEncoding = "UTF-8"
    )

  }

  # Record completion only after outputs are written.

  log_progress(
    gse_id,
    "Completed",
    length(unique(sample_long$GSM)),
    "Metadata extracted"
  )

  # Release memory.

  rm(
    metadata,
    series_metadata,
    sample_metadata,
    platform_metadata,
    study_summary,
    sample_long,
    supplementary_table
  )

  invisible(gc())

  message("Completed: ", gse_id)

  invisible(TRUE)

}


# ============================================================
# 12. RUN EXTRACTION
# ============================================================

completed_accessions <- get_completed_accessions()

remaining_accessions <- setdiff(
  accessions_to_process,
  completed_accessions
)

message("\n========================================")
message("STARTING GEO METADATA EXTRACTION")
message("Requested: ", length(accessions_to_process))
message("Already completed: ", length(intersect(
  accessions_to_process,
  completed_accessions
)))
message("Remaining: ", length(remaining_accessions))
message("========================================\n")

for (i in seq_along(remaining_accessions)) {

  gse_id <- remaining_accessions[i]

  message(
    "\nStudy ",
    i,
    " of ",
    length(remaining_accessions)
  )

  tryCatch(

    extract_one_gse(gse_id),

    error = function(e) {

      message(
        "FAILED: ",
        gse_id,
        " - ",
        e$message
      )

      log_error(
        gse_id,
        e$message
      )

      log_progress(
        gse_id,
        "Failed",
        NA_integer_,
        e$message
      )

    }

  )

  Sys.sleep(PAUSE_SECONDS)

}


# ============================================================
# 13. FINAL EXTRACTION SUMMARY
# ============================================================

completed_accessions <- get_completed_accessions()

completed_this_run <- intersect(
  accessions_to_process,
  completed_accessions
)

failed_accessions <- setdiff(
  accessions_to_process,
  completed_accessions
)

final_summary <- data.frame(
  accessions_requested = length(accessions_to_process),
  completed = length(completed_this_run),
  incomplete_or_failed = length(failed_accessions),
  completion_percentage = round(
    100 * length(completed_this_run) /
      length(accessions_to_process),
    2
  )
)

write.table(
  final_summary,
  file.path(output_dir, "extraction_summary.tsv"),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(log_dir, "session_info.txt")
)

message("\n========================================")
message("EXTRACTION FINISHED")
print(final_summary)
message("========================================")