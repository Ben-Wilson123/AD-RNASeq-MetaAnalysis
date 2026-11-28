
# ============================================================
# ALZHEIMER'S DISEASE GEO METADATA EXTRACTION
#
# Input:  gds_result.txt (559 GEO search results)
# Output: Study, sample, platform, and supplementary metadata
#
# Tool: GEOquery
# Designed for: macOS / Apple Silicon / 8 GB RAM
#
# IMPORTANT:
# - Does NOT download expression matrices
# - Does NOT download FASTQ files
# - Does NOT download supplementary data files
# - Processes one GSE at a time
# - Can resume after interruption
# ============================================================


# ============================================================
# 1. INSTALL AND LOAD PACKAGES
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

# Increase timeout for larger GEO records
options(timeout = 600)


# ============================================================
# 2. PROJECT SETTINGS
# ============================================================

# Input file
input_file <- "gds_result.txt"

# Output directory
output_dir <- "GEO_metadata_559"

# Keep downloaded SOFT files?
# FALSE = delete after extraction to conserve storage
# TRUE  = retain compressed SOFT files as an archive

KEEP_SOFT_FILES <- FALSE

# Retrieve supplementary file inventories?
# This retrieves filenames and URLs, NOT the files themselves.

GET_SUPPLEMENTARY_INVENTORY <- TRUE

# Pause between GEO requests (seconds)
PAUSE_SECONDS <- 0.5

# Expected number of unique accessions
EXPECTED_N <- 559


# ============================================================
# 3. CREATE DIRECTORY STRUCTURE
# ============================================================

directories <- c(
  "study_metadata",
  "sample_metadata",
  "platform_metadata",
  "supplementary_inventory",
  "soft_cache",
  "logs"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

for (d in directories) {
  
  dir.create(
    file.path(output_dir, d),
    showWarnings = FALSE,
    recursive = TRUE
  )
  
}


# ============================================================
# 4. READ AND EXTRACT GEO ACCESSIONS
# ============================================================

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ",
    input_file,
    "\nSet input_file to the correct path."
  )
}

input_lines <- readLines(
  input_file,
  warn = FALSE,
  encoding = "UTF-8"
)

# Extract only explicit Series Accession entries.
# This avoids extracting duplicate GSE identifiers
# from FTP paths and SRA links.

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
  stop("No GEO Series accessions were found.")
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
    length(accessions),
    ". Check the input file."
  )
  
}

# Preserve the accession list and search order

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


# ============================================================
# 5. HELPER FUNCTION: WRITE TSV
# ============================================================

write_tsv <- function(x, filename) {
  
  write.table(
    x,
    file = filename,
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    col.names = TRUE,
    na = "",
    fileEncoding = "UTF-8"
  )
  
}


# ============================================================
# 6. PARSE GEO SOFT METADATA WITHOUT DATA TABLES
# ============================================================

parse_soft_metadata <- function(soft_path) {
  
  # Open compressed or uncompressed SOFT file
  
  if (grepl("\\.gz$", soft_path, ignore.case = TRUE)) {
    
    con <- gzfile(soft_path, open = "rt")
    
  } else {
    
    con <- file(soft_path, open = "rt")
    
  }
  
  on.exit(close(con))
  
  # Current GEO entity
  
  current_entity <- NA_character_
  current_accession <- NA_character_
  
  # Ignore expression/data tables
  
  in_table <- FALSE
  
  # Store metadata records
  
  records <- list()
  record_count <- 0L
  
  repeat {
    
    line <- readLines(
      con,
      n = 1,
      warn = FALSE
    )
    
    if (length(line) == 0) break
    
    # ----------------------------------------------------
    # Skip data tables
    # ----------------------------------------------------
    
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
    
    # ----------------------------------------------------
    # Identify GEO entity
    # SERIES / SAMPLE / PLATFORM
    # ----------------------------------------------------
    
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
    
    # ----------------------------------------------------
    # Extract metadata key/value pairs
    # ----------------------------------------------------
    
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
    
    # Determine metadata category
    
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
    
    # Ensure metadata belongs to current entity
    
    if (
      is.na(current_entity) ||
      current_entity != key_entity
    ) next
    
    # Store original metadata
    
    record_count <- record_count + 1L
    
    records[[record_count]] <- c(
      entity = current_entity,
      accession = current_accession,
      field = field_name,
      value = value
    )
    
  }
  
  # Convert metadata into a data frame
  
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
  
  result <- as.data.frame(
    do.call(rbind, records),
    stringsAsFactors = FALSE
  )
  
  rownames(result) <- NULL
  
  result
  
}


# ============================================================
# 7. HELPER FUNCTION: CREATE SAMPLE-LEVEL WIDE TABLE
# ============================================================

make_sample_wide <- function(sample_metadata) {
  
  if (nrow(sample_metadata) == 0) {
    return(data.frame())
  }
  
  # Combine repeated metadata values for each GSM
  
  aggregated <- aggregate(
    value ~ accession + field,
    data = sample_metadata[
      , c("accession", "field", "value")
    ],
    FUN = function(x) {
      paste(unique(x), collapse = " || ")
    }
  )
  
  # Make field names suitable for R column names
  
  unique_fields <- unique(aggregated$field)
  
  field_map <- setNames(
    make.names(unique_fields, unique = TRUE),
    unique_fields
  )
  
  aggregated$field <- unname(
    field_map[aggregated$field]
  )
  
  # Convert long format to wide format
  
  wide <- reshape(
    aggregated,
    idvar = "accession",
    timevar = "field",
    direction = "wide"
  )
  
  names(wide) <- sub(
    "^value\\.",
    "",
    names(wide)
  )
  
  names(wide)[
    names(wide) == "accession"
  ] <- "GSM"
  
  rownames(wide) <- NULL
  
  wide
  
}


# ============================================================
# 8. HELPER FUNCTION: STUDY SUMMARY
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
# 9. PROGRESS AND ERROR LOGGING
# ============================================================

progress_file <- file.path(
  output_dir,
  "logs",
  "progress.tsv"
)

error_file <- file.path(
  output_dir,
  "logs",
  "errors.txt"
)

log_progress <- function(
    gse,
    metadata_status,
    supplementary_status,
    n_samples,
    message = ""
) {
  
  entry <- data.frame(
    GSE = gse,
    metadata_status = metadata_status,
    supplementary_status = supplementary_status,
    samples = n_samples,
    timestamp = as.character(Sys.time()),
    message = message
  )
  
  write.table(
    entry,
    file = progress_file,
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    col.names = !file.exists(progress_file),
    append = file.exists(progress_file)
  )
  
}

log_error <- function(gse, message) {
  
  cat(
    format(Sys.time()),
    gse,
    message,
    "\n",
    file = error_file,
    append = TRUE
  )
  
}


# ============================================================
# 10. MAIN EXTRACTION FUNCTION
# ============================================================

extract_geo_metadata <- function(gse_id) {
  
  message("\n----------------------------------------")
  message("Processing: ", gse_id)
  message("----------------------------------------")
  
  study_dir <- file.path(
    output_dir,
    "study_metadata"
  )
  
  sample_dir <- file.path(
    output_dir,
    "sample_metadata"
  )
  
  platform_dir <- file.path(
    output_dir,
    "platform_metadata"
  )
  
  supp_dir <- file.path(
    output_dir,
    "supplementary_inventory"
  )
  
  cache_dir <- file.path(
    output_dir,
    "soft_cache"
  )
  
  done_file <- file.path(
    study_dir,
    paste0(gse_id, "_DONE.txt")
  )
  
  # --------------------------------------------------------
  # RESUME: Skip completed studies
  # --------------------------------------------------------
  
  if (file.exists(done_file)) {
    
    message("Already completed. Skipping.")
    
    return(invisible(NULL))
    
  }
  
  # --------------------------------------------------------
  # A. DOWNLOAD FULL GEO SOFT RECORD
  # --------------------------------------------------------
  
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
  
  message("SOFT record downloaded.")
  
  # --------------------------------------------------------
  # B. EXTRACT METADATA
  # --------------------------------------------------------
  
  metadata <- parse_soft_metadata(
    soft_path
  )
  
  if (nrow(metadata) == 0) {
    
    stop("No metadata could be parsed.")
    
  }
  
  message(
    "Metadata fields extracted: ",
    nrow(metadata)
  )
  
  # Split by entity
  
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
  
  # --------------------------------------------------------
  # C. SAVE STUDY METADATA
  # --------------------------------------------------------
  
  write_tsv(
    series_metadata,
    file.path(
      study_dir,
      paste0(gse_id, "_study_metadata.tsv")
    )
  )
  
  # Save one-row study summary
  
  study_summary <- make_study_summary(
    metadata,
    gse_id
  )
  
  write_tsv(
    study_summary,
    file.path(
      study_dir,
      paste0(gse_id, "_study_summary.tsv")
    )
  )
  
  # --------------------------------------------------------
  # D. SAVE SAMPLE METADATA
  # --------------------------------------------------------
  
  write_tsv(
    sample_metadata,
    file.path(
      sample_dir,
      paste0(gse_id, "_sample_metadata_long.tsv")
    )
  )
  
  sample_wide <- make_sample_wide(
    sample_metadata
  )
  
  write_tsv(
    sample_wide,
    file.path(
      sample_dir,
      paste0(gse_id, "_sample_metadata_wide.tsv")
    )
  )
  
  # --------------------------------------------------------
  # E. SAVE PLATFORM METADATA
  # --------------------------------------------------------
  
  write_tsv(
    platform_metadata,
    file.path(
      platform_dir,
      paste0(gse_id, "_platform_metadata.tsv")
    )
  )
  
  # --------------------------------------------------------
  # F. INVENTORY SUPPLEMENTARY FILES
  # --------------------------------------------------------
  
  supplementary_status <- "Not requested"
  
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
            "Supplementary inventory:",
            e$message
          )
        )
        
        NULL
        
      }
      
    )
    
    if (!is.null(supplementary)) {
      
      write_tsv(
        as.data.frame(supplementary),
        file.path(
          supp_dir,
          paste0(
            gse_id,
            "_supplementary_inventory.tsv"
          )
        )
      )
      
      supplementary_status <- "Retrieved"
      
    } else {
      
      supplementary_status <- "Unavailable or failed"
      
    }
    
  }
  
  # --------------------------------------------------------
  # G. REMOVE TEMPORARY SOFT FILE
  # --------------------------------------------------------
  
  if (!KEEP_SOFT_FILES) {
    
    unlink(soft_path)
    
  }
  
  # --------------------------------------------------------
  # H. MARK STUDY AS COMPLETE
  # --------------------------------------------------------
  
  writeLines(
    paste(
      "Metadata extraction completed:",
      Sys.time()
    ),
    done_file
  )
  
  # Release memory
  
  rm(
    metadata,
    series_metadata,
    sample_metadata,
    platform_metadata,
    sample_wide,
    study_summary
  )
  
  invisible(gc())
  
  log_progress(
    gse_id,
    "Completed",
    supplementary_status,
    nrow(make_sample_wide(
      read.delim(
        file.path(
          sample_dir,
          paste0(
            gse_id,
            "_sample_metadata_long.tsv"
          )
        ),
        check.names = FALSE
      )
    ))
  )
  
  message("Completed: ", gse_id)
  
  invisible(TRUE)
  
}


# ============================================================
# 11. RUN ALL 559 GEO STUDIES
# ============================================================

message("\n========================================")
message("STARTING GEO METADATA EXTRACTION")
message("Total accessions: ", length(accessions))
message("========================================\n")

for (i in seq_along(accessions)) {
  
  gse_id <- accessions[i]
  
  message(
    "\nStudy ",
    i,
    " of ",
    length(accessions)
  )
  
  tryCatch(
    
    extract_geo_metadata(gse_id),
    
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
        "Not completed",
        NA_integer_,
        e$message
      )
      
    }
    
  )
  
  # Avoid making requests too rapidly
  
  Sys.sleep(PAUSE_SECONDS)
  
}


# ============================================================
# 12. FINAL PROJECT SUMMARY
# ============================================================

done_files <- list.files(
  file.path(output_dir, "study_metadata"),
  pattern = "_DONE\\.txt$"
)

completed <- sub(
  "_DONE\\.txt$",
  "",
  done_files
)

failed <- setdiff(
  accessions,
  completed
)

final_summary <- data.frame(
  total_accessions = length(accessions),
  completed = length(completed),
  incomplete_or_failed = length(failed),
  completion_percentage = round(
    100 * length(completed) / length(accessions),
    2
  )
)

write_tsv(
  final_summary,
  file.path(
    output_dir,
    "final_extraction_summary.tsv"
  )
)

write_tsv(
  data.frame(GSE = failed),
  file.path(
    output_dir,
    "incomplete_accessions.tsv"
  )
)

# Record R and package versions

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_dir,
    "logs",
    "session_info.txt"
  )
)

message("\n========================================")
message("EXTRACTION FINISHED")
message("Completed: ", length(completed))
message("Incomplete: ", length(failed))
message("========================================")

