
# ============================================================
# SCRIPT 07: UNIFIED SINGLE-CELL GEO METADATA EXTRACTION
#
# Processes:
#   - Batch 1
#   - Batch 2
#   - Batch 3
#
# Extracts:
#   - GEO Series metadata
#   - GEO sample (GSM) metadata
#
# Does NOT download:
#   - Expression matrices
#   - FASTQ files
#   - RDS files
#   - H5AD files
#
# Designed for:
#   - macOS / Apple Silicon
#   - Limited RAM
# ============================================================

library(GEOquery)

# ============================================================
# 1. PROJECT PATHS
# ============================================================

project_dir <- file.path(
  path.expand("~"),
  "Desktop",
  "HDS_Computing_Final"
)

review_dir <- file.path(
  project_dir,
  "GEO_count_data_screening",
  "candidate_prioritization",
  "single_cell_batches"
)

dir.create(
  review_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

collapse_field <- function(x) {
  
  if (is.null(x) || length(x) == 0) {
    return(NA_character_)
  }
  
  x <- unlist(x, use.names = FALSE)
  
  if (length(x) == 0) {
    return(NA_character_)
  }
  
  paste(as.character(x), collapse = " | ")
}


extract_fields <- function(metadata, fields) {
  
  result <- lapply(fields, function(field) {
    collapse_field(metadata[[field]])
  })
  
  as.data.frame(
    result,
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) |>
    setNames(fields)
}

# ============================================================
# 3. METADATA FIELDS
# ============================================================

series_fields <- c(
  "title",
  "summary",
  "overall_design",
  "type",
  "platform_id",
  "relation",
  "supplementary_file",
  "submission_date",
  "last_update_date"
)

sample_fields <- c(
  "title",
  "source_name_ch1",
  "organism_ch1",
  "characteristics_ch1",
  "molecule_ch1",
  "description",
  "extract_protocol_ch1",
  "data_processing",
  "supplementary_file"
)

# ============================================================
# 4. INITIALIZE COMBINED RESULTS
# ============================================================

all_series_results <- list()
all_sample_results <- list()
all_error_results <- list()

# ============================================================
# 5. PROCESS ALL THREE BATCHES
# ============================================================

for (batch_number in 1:3) {
  
  cat("\n\n")
  cat("========================================\n")
  cat("PROCESSING BATCH", batch_number, "\n")
  cat("========================================\n")
  
  batch_file <- file.path(
    review_dir,
    paste0(
      "single_cell_eligibility_batch_",
      batch_number,
      ".tsv"
    )
  )
  
  if (!file.exists(batch_file)) {
    
    warning(
      "Batch file not found: ",
      batch_file
    )
    
    next
  }
  
  batch <- read.delim(
    batch_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  gses <- unique(batch$GSE)
  gses <- gses[!is.na(gses)]
  
  cat(
    "Unique studies in batch:",
    length(gses),
    "\n"
  )
  
  series_results <- list()
  sample_results <- list()
  error_results <- list()
  
  # ----------------------------------------------------------
  # 5A. RETRIEVE EACH GEO SERIES
  # ----------------------------------------------------------
  
  for (i in seq_along(gses)) {
    
    gse_id <- gses[i]
    
    cat(
      "\nRetrieving",
      gse_id,
      "(",
      i,
      "of",
      length(gses),
      ")\n"
    )
    
    tryCatch({
      
      gse_object <- getGEO(
        gse_id,
        GSEMatrix = FALSE
      )
      
      # ------------------------------------------------------
      # Series-level metadata
      # ------------------------------------------------------
      
      series_meta <- Meta(gse_object)
      
      series_row <- extract_fields(
        series_meta,
        series_fields
      )
      
      series_row$GSE <- gse_id
      series_row$batch <- batch_number
      
      series_results[[gse_id]] <- series_row
      
      # ------------------------------------------------------
      # Sample-level metadata
      # ------------------------------------------------------
      
      gsm_objects <- GSMList(gse_object)
      
      cat(
        "GSM records:",
        length(gsm_objects),
        "\n"
      )
      
      for (gsm_id in names(gsm_objects)) {
        
        gsm_meta <- Meta(gsm_objects[[gsm_id]])
        
        sample_row <- extract_fields(
          gsm_meta,
          sample_fields
        )
        
        sample_row$GSE <- gse_id
        sample_row$GSM <- gsm_id
        sample_row$batch <- batch_number
        
        sample_results[[gsm_id]] <- sample_row
      }
      
    }, error = function(e) {
      
      cat(
        "ERROR retrieving",
        gse_id,
        ":",
        conditionMessage(e),
        "\n"
      )
      
      error_results[[gse_id]] <<- data.frame(
        GSE = gse_id,
        batch = batch_number,
        error = conditionMessage(e),
        stringsAsFactors = FALSE
      )
    })
  }
  
  # ----------------------------------------------------------
  # 5B. SAVE BATCH-SPECIFIC OUTPUTS
  # ----------------------------------------------------------
  
  if (length(series_results) > 0) {
    
    series_table <- do.call(
      rbind,
      series_results
    )
    
    rownames(series_table) <- NULL
    
    write.table(
      series_table,
      file.path(
        review_dir,
        paste0(
          "batch",
          batch_number,
          "_series_metadata.tsv"
        )
      ),
      sep = "\t",
      quote = TRUE,
      row.names = FALSE
    )
    
    all_series_results <- c(
      all_series_results,
      series_results
    )
  }
  
  if (length(sample_results) > 0) {
    
    sample_table <- do.call(
      rbind,
      sample_results
    )
    
    rownames(sample_table) <- NULL
    
    write.table(
      sample_table,
      file.path(
        review_dir,
        paste0(
          "batch",
          batch_number,
          "_sample_metadata.tsv"
        )
      ),
      sep = "\t",
      quote = TRUE,
      row.names = FALSE
    )
    
    all_sample_results <- c(
      all_sample_results,
      sample_results
    )
  }
  
  if (length(error_results) > 0) {
    
    error_table <- do.call(
      rbind,
      error_results
    )
    
    write.table(
      error_table,
      file.path(
        review_dir,
        paste0(
          "batch",
          batch_number,
          "_retrieval_errors.tsv"
        )
      ),
      sep = "\t",
      quote = TRUE,
      row.names = FALSE
    )
    
    all_error_results <- c(
      all_error_results,
      error_results
    )
  }
  
  # ----------------------------------------------------------
  # 5C. PRINT BATCH SUMMARY
  # ----------------------------------------------------------
  
  cat("\nBatch", batch_number, "summary:\n")
  
  cat(
    "Successfully retrieved studies:",
    length(series_results),
    "\n"
  )
  
  cat(
    "Sample records retrieved:",
    length(sample_results),
    "\n"
  )
  
  cat(
    "Studies with retrieval errors:",
    length(error_results),
    "\n"
  )
}

# ============================================================
# 6. SAVE COMBINED OUTPUTS
# ============================================================

if (length(all_series_results) > 0) {
  
  combined_series <- do.call(
    rbind,
    all_series_results
  )
  
  rownames(combined_series) <- NULL
  
  write.table(
    combined_series,
    file.path(
      review_dir,
      "all_batches_series_metadata.tsv"
    ),
    sep = "\t",
    quote = TRUE,
    row.names = FALSE
  )
}

if (length(all_sample_results) > 0) {
  
  combined_samples <- do.call(
    rbind,
    all_sample_results
  )
  
  rownames(combined_samples) <- NULL
  
  write.table(
    combined_samples,
    file.path(
      review_dir,
      "all_batches_sample_metadata.tsv"
    ),
    sep = "\t",
    quote = TRUE,
    row.names = FALSE
  )
}

if (length(all_error_results) > 0) {
  
  combined_errors <- do.call(
    rbind,
    all_error_results
  )
  
  rownames(combined_errors) <- NULL
  
  write.table(
    combined_errors,
    file.path(
      review_dir,
      "all_batches_retrieval_errors.tsv"
    ),
    sep = "\t",
    quote = TRUE,
    row.names = FALSE
  )
}

# ============================================================
# 7. FINAL SUMMARY
# ============================================================

cat("\n\n")
cat("========================================\n")
cat("SCRIPT 07 COMPLETE\n")
cat("========================================\n")

cat(
  "\nSuccessfully retrieved unique studies:",
  length(unique(vapply(
    all_series_results,
    function(x) x$GSE,
    character(1)
  ))),
  "\n"
)

cat(
  "Sample records retrieved:",
  length(all_sample_results),
  "\n"
)

cat(
  "Studies with retrieval errors:",
  length(all_error_results),
  "\n"
)

cat("\nOutput directory:\n")
cat(review_dir, "\n")

cat("\nGenerated metadata files:\n")

print(
  list.files(
    review_dir,
    pattern = "metadata\\.tsv$|retrieval_errors\\.tsv$",
    full.names = FALSE
  )
)

cat("\n========================================\n")
cat("END OF SCRIPT 07\n")
cat("========================================\n")
