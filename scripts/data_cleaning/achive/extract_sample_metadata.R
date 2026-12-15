suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
})

accessions <- c(
  "GSE159699",
  "GSE163877",
  "GSE184942"
)

out_dir <- "scripts/data_cleaning/QC/sample_metadata"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (acc in accessions) {

  message("Retrieving ", acc)

  gse <- getGEO(
    acc,
    GSEMatrix = TRUE,
    getGPL = FALSE
  )

  if (is.list(gse)) {
    eset <- gse[[1]]
  } else {
    eset <- gse
  }

  metadata <- pData(eset)

  # Preserve the complete metadata
  write.csv(
    metadata,
    file.path(out_dir, paste0(acc, "_sample_metadata.csv")),
    row.names = FALSE
  )

  # Print the most useful fields for review
  relevant <- grep(
    "geo_accession|title|source_name_ch1|characteristics_ch1|description",
    names(metadata),
    value = TRUE,
    ignore.case = TRUE
  )

  cat("\n", acc, "\n")
  print(metadata[, relevant, drop = FALSE], row.names = FALSE)
}