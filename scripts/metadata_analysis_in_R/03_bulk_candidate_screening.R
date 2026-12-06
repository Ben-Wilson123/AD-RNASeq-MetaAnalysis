
# ============================================================
# SCRIPT 03: CONSERVATIVE BULK RNA-SEQ CANDIDATE SCREENING
#
# Project: Alzheimer's disease GEO transcriptomics
#
# Purpose:
#   First-pass triage of GEO studies using the existing
#   study_screening.tsv file.
#
# Important:
#   - Preserves all studies.
#   - Does not exclude studies because descriptions omit
#     important eligibility information.
#   - Distinguishes explicit evidence from missing evidence.
#   - Separates conventional and specialized bulk RNA-seq.
#   - Identifies small-RNA, single-cell, spatial, and mixed
#     sequencing approaches.
#   - Retains mixed studies for component-level review.
#   - Does NOT establish final study eligibility.
#
# Input:
#   metadata/GEO_metadata_559_clean/study_screening.tsv
#
# Outputs:
#   bulk_candidate_screening.tsv
#   bulk_candidate_shortlist.tsv
#   bulk_candidate_screening_summary.txt
# ============================================================


# ------------------------------------------------------------
# 1. DIRECTORIES
# ------------------------------------------------------------

input_file <- file.path(
  "metadata",
  "GEO_metadata_559_clean",
  "study_screening.tsv"
)

output_dir <- file.path(
  "metadata",
  "GEO_metadata_559_clean"
)

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ",
    input_file,
    "\nRun this script from the project root."
  )
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 2. READ INPUT
# ------------------------------------------------------------

geo <- read.delim(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "GSE",
  "title",
  "summary",
  "organism",
  "experiment_type",
  "platforms",
  "sample_count"
)

missing_columns <- setdiff(
  required_columns,
  colnames(geo)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Combine descriptive fields for screening.
# Accession and sample count are excluded from text matching.

geo$text_for_screening <- tolower(
  paste(
    geo$title,
    geo$summary,
    geo$organism,
    geo$experiment_type,
    geo$platforms,
    sep = " "
  )
)

geo$text_for_screening[
  is.na(geo$text_for_screening)
] <- ""

txt <- geo$text_for_screening


# ------------------------------------------------------------
# 3. PATTERN-MATCHING HELPER
# ------------------------------------------------------------

has_pattern <- function(x, pattern) {
  grepl(
    pattern,
    x,
    ignore.case = TRUE,
    perl = TRUE
  )
}


# ------------------------------------------------------------
# 4. BIOLOGICAL AND EXPERIMENTAL EVIDENCE
# ------------------------------------------------------------


# ---- Human evidence ----------------------------------------

has_human <- has_pattern(
  txt,
  "homo sapiens|human|\\bhumans\\b"
)

geo$human_evidence <- ifelse(
  has_human,
  "Identified",
  "Not identified in description"
)


# ---- Alzheimer's disease relevance ------------------------

AD_relevance_pattern <- paste(
  "alzheimer",
  "\\bAD\\b",
  "amyloid[- ]?beta",
  "amyloid beta",
  "\\bAβ\\b",
  "neurofibrillary tangle",
  "tau pathology",
  "tauopathy",
  sep = "|"
)

has_AD_relevance <- has_pattern(
  txt,
  AD_relevance_pattern
)

geo$AD_evidence <- ifelse(
  has_AD_relevance,
  "Identified",
  "Not identified in description"
)


# ---- Brain / CNS evidence ---------------------------------

brain_pattern <- paste(
  "brain",
  "cortex|cortical",
  "hippocamp",
  "entorhinal",
  "temporal lobe",
  "frontal lobe",
  "parietal lobe",
  "occipital lobe",
  "prefrontal",
  "cerebell",
  "amygdala",
  "striat",
  "neocortex",
  "substantia nigra",
  "white matter",
  "gray matter|grey matter",
  "central nervous system",
  "\\bCNS\\b",
  "neuron|neuronal",
  "glia|glial",
  sep = "|"
)

has_brain <- has_pattern(
  txt,
  brain_pattern
)

geo$brain_evidence <- ifelse(
  has_brain,
  "Identified",
  "Not identified in description"
)


# ---- Postmortem evidence ----------------------------------

postmortem_pattern <- paste(
  "postmortem",
  "post-mortem",
  "post mortem",
  "autopsy",
  "autopsy tissue",
  "brain bank",
  "human cadaver",
  "deceased donor",
  "postmortem interval",
  "\\bPMI\\b",
  sep = "|"
)

postmortem_negative_pattern <- paste(
  "induced pluripotent",
  "\\biPSC\\b",
  "stem cell line",
  "cell line",
  "organoid",
  "in vitro",
  "cell culture",
  "cultured cells",
  "amyloid[- ]?beta.*treated",
  "transfected cells",
  "animal model",
  "mouse model",
  "murine model",
  sep = "|"
)

postmortem_positive <- has_pattern(
  txt,
  postmortem_pattern
)

postmortem_negative <- has_pattern(
  txt,
  postmortem_negative_pattern
)

geo$postmortem_evidence <- ifelse(
  postmortem_positive,
  "Confirmed in description",
  ifelse(
    postmortem_negative,
    "Model-system evidence present; human tissue status unclear",
    "Unclear"
  )
)


# ---- Sequencing modality evidence -------------------------

single_cell_pattern <- paste(
  "single.cell",
  "single cell",
  "single.nucleus",
  "single nucleus",
  "\\bsnRNA\\b",
  "\\bscRNA\\b",
  "single nuclei",
  "single-cell RNA",
  "single-nucleus RNA",
  sep = "|"
)

spatial_pattern <- paste(
  "spatial transcript",
  "spatial RNA",
  "visium",
  "10x visium",
  "slide.seq",
  "MERFISH",
  "seqfish",
  "in situ sequencing",
  sep = "|"
)

small_rna_pattern <- paste(
  "small RNA",
  "small-RNA",
  "microRNA",
  "miRNA sequencing",
  "miRNA-seq",
  "microRNA-seq",
  "miRNome",
  "piRNA sequencing",
  "small non.coding RNA",
  "small noncoding RNA",
  sep = "|"
)

# Explicit combinations of bulk and single-cell/nucleus methods.
# Multi-omics terminology alone does not establish mixed
# RNA-sequencing modalities.

mixed_modality_pattern <- paste(
  "single.cell.{0,100}bulk",
  "bulk.{0,100}single.cell",
  "single.nucleus.{0,100}bulk",
  "bulk.{0,100}single.nucleus",
  "snRNA.{0,100}bulk",
  "bulk.{0,100}snRNA",
  "scRNA.{0,100}bulk",
  "bulk.{0,100}scRNA",
  "bulk and single.cell",
  "single.cell and bulk",
  "bulk and single.nucleus",
  "single.nucleus and bulk",
  sep = "|"
)

# Specialized bulk approaches.
# These are retained separately from conventional bulk.

specialized_bulk_pattern <- paste(
  "synaptosome",
  "synaptic fraction",
  "sorted microglia",
  "isolated microglia",
  "sorted neuron",
  "sorted cell",
  "cell.enriched",
  "laser capture",
  "laser-capture",
  "nuclei sorting",
  "\\bFACS\\b",
  "\\bMACS\\b",
  sep = "|"
)

# Bulk-specific evidence.
# Generic RNA-seq terminology is not sufficient by itself.

explicit_bulk_pattern <- paste(
  "bulk RNA",
  "bulk transcript",
  "whole tissue RNA",
  "whole brain RNA",
  "poly.?A selected",
  "polyadenylated RNA",
  "total RNA sequencing",
  "mRNA sequencing",
  "strand.specific RNA",
  "stranded RNA",
  "featurecounts",
  "feature counts",
  "htseq.count",
  "htseq-count",
  sep = "|"
)

# General RNA-seq evidence.

explicit_rnaseq_pattern <- paste(
  "RNA.seq",
  "RNA sequencing",
  "transcriptome sequencing",
  "transcriptomic sequencing",
  "RNAseq",
  "mRNA sequencing",
  sep = "|"
)

has_single_cell <- has_pattern(
  txt,
  single_cell_pattern
)

has_spatial <- has_pattern(
  txt,
  spatial_pattern
)

has_small_rna <- has_pattern(
  txt,
  small_rna_pattern
)

has_specialized_bulk <- has_pattern(
  txt,
  specialized_bulk_pattern
)

has_explicit_bulk <- has_pattern(
  txt,
  explicit_bulk_pattern
)

has_explicit_rnaseq <- has_pattern(
  txt,
  explicit_rnaseq_pattern
)

has_bulk_rnaseq <- (
  has_explicit_bulk &
  has_explicit_rnaseq
)

# Mixed modality can be identified through explicit wording
# or simultaneous evidence of bulk and another modality.

has_mixed <- (
  has_pattern(txt, mixed_modality_pattern) |
  (
    has_single_cell &
    (has_bulk_rnaseq | has_specialized_bulk)
  ) |
  (
    has_spatial &
    (has_bulk_rnaseq | has_specialized_bulk)
  ) |
  (
    has_small_rna &
    has_bulk_rnaseq
  )
)

# Evidence fields are retained individually so that a mixed
# study does not lose information about its possible components.

geo$small_rna_evidence <- ifelse(
  has_small_rna,
  "Identified",
  "Not identified"
)

geo$single_cell_evidence <- ifelse(
  has_single_cell,
  "Identified",
  "Not identified"
)

geo$spatial_evidence <- ifelse(
  has_spatial,
  "Identified",
  "Not identified"
)

geo$bulk_rnaseq_evidence <- ifelse(
  has_bulk_rnaseq,
  "Identified",
  "Not identified"
)

geo$specialized_bulk_evidence <- ifelse(
  has_specialized_bulk,
  "Identified",
  "Not identified"
)

geo$mixed_modality_evidence <- ifelse(
  has_mixed,
  "Identified",
  "Not identified"
)

# Assign one primary modality label while preserving the
# individual evidence fields above.

geo$modality_evidence <- ifelse(
  has_mixed,
  "Mixed modality; investigate separable bulk component",
  ifelse(
    has_single_cell & has_spatial,
    "Single-cell and spatial",
    ifelse(
      has_small_rna,
      "Small-RNA sequencing; not conventional mRNA bulk",
      ifelse(
        has_single_cell,
        "Explicit single-cell / single-nucleus",
        ifelse(
          has_spatial,
          "Explicit spatial",
          ifelse(
            has_specialized_bulk,
            "Specialized bulk; verify RNA-seq component",
            ifelse(
              has_bulk_rnaseq,
              "Explicit conventional bulk RNA-seq evidence",
              ifelse(
                has_explicit_rnaseq,
                "Explicit RNA-seq; bulk requires confirmation",
                "Unclear / not specified"
              )
            )
          )
        )
      )
    )
  )
)


# ------------------------------------------------------------
# 5. AD CASE AND HEALTHY CONTROL EVIDENCE
# ------------------------------------------------------------

# AD relevance is not equivalent to an actual AD case group.

AD_case_pattern <- paste(
  "\\bAD\\b.{0,40}\\b(cases?|patients?|subjects?|donors?|samples?|individuals?|participants?|group)\\b",
  "\\b(cases?|patients?|subjects?|donors?|samples?|individuals?|participants?)\\b.{0,40}\\bAD\\b",
  "alzheimer.{0,60}\\b(cases?|patients?|subjects?|donors?|samples?|individuals?|participants?|group)\\b",
  "\\b(cases?|patients?|subjects?|donors?|samples?|individuals?|participants?)\\b.{0,60}alzheimer",
  "diagnosed with alzheimer",
  "sporadic AD",
  "familial AD",
  "late.onset AD",
  "early.onset AD",
  sep = "|"
)

healthy_control_pattern <- paste(
  "healthy controls?",
  "cognitively normal",
  "cognitively healthy",
  "cognitively unimpaired",
  "normal controls?",
  "non.demented",
  "nondemented",
  "neurologically normal",
  "neurologically healthy",
  "unaffected controls?",
  "without dementia",
  "no dementia",
  "no cognitive impairment",
  sep = "|"
)

generic_control_pattern <- paste(
  "control subjects?",
  "control groups?",
  "control samples?",
  "control donors?",
  "\\bcontrols\\b",
  "\\bcontrol\\b",
  sep = "|"
)

has_AD_case <- has_pattern(
  txt,
  AD_case_pattern
)

has_healthy_control <- has_pattern(
  txt,
  healthy_control_pattern
)

has_generic_control <- has_pattern(
  txt,
  generic_control_pattern
)

geo$healthy_control_evidence <- ifelse(
  has_healthy_control,
  "Healthy / cognitively normal controls identified",
  ifelse(
    has_generic_control,
    "Control group mentioned; health status unclear",
    "Not identified in description"
  )
)

geo$AD_control_evidence <- ifelse(
  has_AD_case & has_healthy_control,
  "AD case and healthy-control terminology identified",
  ifelse(
    has_AD_case & has_generic_control,
    "AD case identified; control health status unclear",
    ifelse(
      has_AD_case,
      "AD case identified; healthy control unclear",
      ifelse(
        has_healthy_control,
        "Healthy controls identified; AD case group unclear",
        ifelse(
          has_generic_control,
          "Control terminology identified; AD case group unclear",
          "Neither clearly identified"
        )
      )
    )
  )
)


# ------------------------------------------------------------
# 6. PERIPHERAL TISSUE EVIDENCE
# ------------------------------------------------------------

peripheral_pattern <- paste(
  "peripheral blood",
  "whole blood",
  "blood plasma",
  "serum",
  "\\bPBMC\\b",
  "peripheral mononuclear",
  "skeletal muscle",
  "liver tissue",
  "lung tissue",
  "skin biopsy",
  "adipose tissue",
  sep = "|"
)

has_peripheral <- has_pattern(
  txt,
  peripheral_pattern
)

geo$peripheral_tissue_evidence <- ifelse(
  has_peripheral,
  "Identified",
  "Not identified"
)


# ------------------------------------------------------------
# 7. CONSERVATIVE TRIAGE CATEGORIES
# ------------------------------------------------------------

# Specialized modality includes:
#   - Small-RNA sequencing
#   - Single-cell / single-nucleus sequencing
#   - Spatial transcriptomics
#   - Mixed sequencing modalities
#   - Specialized bulk approaches

specialized_modality <- (
  has_single_cell |
  has_spatial |
  has_small_rna |
  has_mixed |
  has_specialized_bulk
)


# A model-system mention alone is not enough to exclude a
# study when brain or human evidence is also present.
#
# The strongest model-only exclusion signal requires:
#   - Model-system terminology
#   - No explicit postmortem evidence
#   - No brain tissue evidence

clear_in_vitro_only <- (
  postmortem_negative &
  !postmortem_positive &
  !has_brain
)


# Peripheral-only studies without brain evidence.

clear_non_brain <- (
  has_peripheral &
  !has_brain
)


# AD relevance and brain evidence define a broad candidate.

AD_brain_candidate <- (
  has_AD_relevance &
  has_brain
)


# Conventional bulk candidates exclude specialized and
# alternative sequencing approaches.

explicit_bulk_candidate <- (
  has_bulk_rnaseq &
  !has_single_cell &
  !has_spatial &
  !has_small_rna &
  !has_mixed &
  !has_specialized_bulk
)


# Strong AD/control evidence requires both an AD case group
# and explicit healthy-control terminology.

AD_control_candidate <- (
  has_AD_case &
  has_healthy_control
)


# Initialize all studies as requiring review.

geo$screening_category <- "Review / unclear"


# Likely exclusions.

geo$screening_category[
  clear_in_vitro_only | clear_non_brain
] <- "Likely exclude"


# Specialized modalities are retained separately.

geo$screening_category[
  specialized_modality &
  !clear_in_vitro_only &
  !clear_non_brain
] <- "Specialized modality"


# Potential candidates.

geo$screening_category[
  AD_brain_candidate &
  !specialized_modality &
  !clear_in_vitro_only &
  !clear_non_brain
] <- "Potential candidate"


# High-priority candidates require all of the following:
#   - AD relevance and brain evidence
#   - Explicit postmortem evidence
#   - Explicit conventional bulk RNA-seq evidence
#   - AD case-group evidence
#   - Healthy-control evidence

high_priority <- (
  AD_brain_candidate &
  postmortem_positive &
  explicit_bulk_candidate &
  AD_control_candidate
)

geo$screening_category[
  high_priority &
  !clear_in_vitro_only &
  !clear_non_brain
] <- "High-priority candidate"


# ------------------------------------------------------------
# 8. DYNAMIC REVIEW NOTES
# ------------------------------------------------------------

geo$screening_notes <- ""

for (i in seq_len(nrow(geo))) {

  category <- geo$screening_category[i]

  reasons <- character(0)

  if (category == "High-priority candidate") {

    reasons <- c(
      reasons,
      "Strong description-level evidence; verify donor-level metadata and raw counts"
    )

  } else if (category == "Potential candidate") {

    if (!postmortem_positive[i]) {
      reasons <- c(
        reasons,
        "Postmortem status requires confirmation"
      )
    }

    if (!has_bulk_rnaseq[i]) {
      reasons <- c(
        reasons,
        "Bulk RNA-seq modality requires confirmation"
      )
    }

    if (!has_AD_case[i]) {
      reasons <- c(
        reasons,
        "AD case-group evidence requires confirmation"
      )
    }

    if (!has_healthy_control[i]) {
      reasons <- c(
        reasons,
        "Healthy-control status requires confirmation"
      )
    }

    reasons <- c(
      reasons,
      "Verify donor metadata and count availability"
    )

  } else if (category == "Specialized modality") {

    if (has_small_rna[i]) {
      reasons <- c(
        reasons,
        "Small-RNA sequencing; assess separately from mRNA bulk"
      )
    }

    if (has_single_cell[i] || has_spatial[i]) {
      reasons <- c(
        reasons,
        "Single-cell/spatial component requires separate assessment"
      )
    }

    if (has_mixed[i]) {
      reasons <- c(
        reasons,
        "Investigate whether a separable bulk component exists"
      )
    }

    if (has_specialized_bulk[i]) {
      reasons <- c(
        reasons,
        "Assess as specialized bulk rather than whole-tissue bulk"
      )
    }

    reasons <- c(
      reasons,
      "Verify sample groups and raw count availability"
    )

  } else if (category == "Likely exclude") {

    if (clear_in_vitro_only[i]) {
      reasons <- c(
        reasons,
        "Description suggests a model-only study without identified brain tissue"
      )
    }

    if (clear_non_brain[i]) {
      reasons <- c(
        reasons,
        "Peripheral/non-brain tissue identified without brain evidence"
      )
    }

    reasons <- c(
      reasons,
      "Verify before final exclusion"
    )

  } else {

    reasons <- c(
      reasons,
      "Insufficient description-level evidence"
    )

    if (postmortem_negative[i] && !postmortem_positive[i]) {
      reasons <- c(
        reasons,
        "Model-system terminology also present"
      )
    }

    reasons <- c(
      reasons,
      "Do not exclude without further metadata review"
    )
  }

  geo$screening_notes[i] <- paste(
    unique(reasons),
    collapse = "; "
  )
}


# ------------------------------------------------------------
# 9. SORT RESULTS
# ------------------------------------------------------------

category_order <- c(
  "High-priority candidate",
  "Potential candidate",
  "Specialized modality",
  "Review / unclear",
  "Likely exclude"
)

geo$screening_category <- factor(
  geo$screening_category,
  levels = category_order
)

geo <- geo[
  order(
    geo$screening_category,
    geo$GSE
  ),
]

geo$screening_category <- as.character(
  geo$screening_category
)


# ------------------------------------------------------------
# 10. CREATE OUTPUT FILES
# ------------------------------------------------------------

screening_file <- file.path(
  output_dir,
  "bulk_candidate_screening.tsv"
)

shortlist_file <- file.path(
  output_dir,
  "bulk_candidate_shortlist.tsv"
)

summary_file <- file.path(
  output_dir,
  "bulk_candidate_screening_summary.txt"
)


# Full screening table: all studies retained.

write.table(
  geo[
    ,
    setdiff(
      colnames(geo),
      "text_for_screening"
    ),
    drop = FALSE
  ],
  screening_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)


# Shortlist: all studies except likely exclusions.
# Review / unclear studies are intentionally retained.

shortlist <- geo[
  geo$screening_category != "Likely exclude",
  ,
  drop = FALSE
]

write.table(
  shortlist[
    ,
    setdiff(
      colnames(shortlist),
      "text_for_screening"
    ),
    drop = FALSE
  ],
  shortlist_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  na = ""
)


# ------------------------------------------------------------
# 11. GENERATE SUMMARY
# ------------------------------------------------------------

category_counts <- table(
  factor(
    geo$screening_category,
    levels = category_order
  )
)

summary_lines <- c(
  "ALZHEIMER'S GEO BULK RNA-SEQ CANDIDATE SCREENING",
  "================================================",
  "",
  paste("Total studies screened:", nrow(geo)),
  paste("Unique accessions:", length(unique(geo$GSE))),
  "",
  "SCREENING CATEGORY COUNTS",
  "-------------------------"
)

for (category in names(category_counts)) {
  summary_lines <- c(
    summary_lines,
    paste(
      category,
      ":",
      as.integer(category_counts[category])
    )
  )
}

summary_lines <- c(
  summary_lines,
  "",
  "DESCRIPTION-LEVEL BIOLOGICAL EVIDENCE",
  "-------------------------------------",
  paste(
    "Human evidence identified:",
    sum(has_human)
  ),
  paste(
    "AD relevance identified:",
    sum(has_AD_relevance)
  ),
  paste(
    "Brain evidence identified:",
    sum(has_brain)
  ),
  paste(
    "Postmortem confirmed in description:",
    sum(postmortem_positive)
  ),
  paste(
    "Model-system terminology identified:",
    sum(postmortem_negative)
  ),
  "",
  "DESCRIPTION-LEVEL MODALITY EVIDENCE",
  "-----------------------------------",
  paste(
    "Explicit RNA-seq evidence:",
    sum(has_explicit_rnaseq)
  ),
  paste(
    "Explicit bulk RNA-seq evidence:",
    sum(has_bulk_rnaseq)
  ),
  paste(
    "Specialized bulk evidence:",
    sum(has_specialized_bulk)
  ),
  paste(
    "Single-cell / single-nucleus evidence:",
    sum(has_single_cell)
  ),
  paste(
    "Spatial sequencing evidence:",
    sum(has_spatial)
  ),
  paste(
    "Small-RNA sequencing evidence:",
    sum(has_small_rna)
  ),
  paste(
    "Mixed modality evidence:",
    sum(has_mixed)
  ),
  "",
  "DESCRIPTION-LEVEL GROUP EVIDENCE",
  "--------------------------------",
  paste(
    "AD case-group evidence:",
    sum(has_AD_case)
  ),
  paste(
    "Healthy-control evidence:",
    sum(has_healthy_control)
  ),
  paste(
    "Generic control terminology:",
    sum(has_generic_control)
  ),
  paste(
    "Both AD case and healthy-control evidence:",
    sum(AD_control_candidate)
  ),
  "",
  "OUTPUT FILES",
  "------------",
  screening_file,
  shortlist_file,
  summary_file,
  "",
  "INTERPRETATION",
  "--------------",
  "This is a first-pass screening tool, not a final eligibility assessment.",
  "An Alzheimer's disease mention alone does not establish an AD case group.",
  "Generic control terminology does not establish cognitively healthy controls.",
  "Generic RNA-seq terminology does not establish bulk RNA-seq.",
  "Small-RNA sequencing is not treated as conventional mRNA bulk RNA-seq.",
  "Multi-omics terminology alone does not establish mixed RNA-sequencing modality.",
  "Specialized bulk approaches are retained separately from whole-tissue bulk.",
  "Mixed studies are retained for review of potentially separable components.",
  "Model-system terminology alone does not establish that a study is model-only.",
  "Missing evidence in abbreviated GEO descriptions is not proof of absence.",
  "Series Matrix availability does not establish raw integer count availability.",
  "All shortlisted studies require manual review of sample-level metadata,",
  "tissue provenance, donor diagnoses, sequencing modality, and supplementary files."
)

writeLines(
  summary_lines,
  summary_file
)


# ------------------------------------------------------------
# 12. PRINT RESULTS
# ------------------------------------------------------------

cat("\nSCREENING COMPLETE\n")
cat("==================\n\n")

cat("Studies screened:", nrow(geo), "\n")
cat("Unique accessions:", length(unique(geo$GSE)), "\n\n")

cat("Category counts:\n")
print(category_counts)

cat("\nShortlist size:", nrow(shortlist), "\n\n")

cat("Files written:\n")
cat(screening_file, "\n")
cat(shortlist_file, "\n")
cat(summary_file, "\n")
