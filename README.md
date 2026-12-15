# Alzheimer's Disease RNA-seq Meta-Analysis

## Project Overview

This project is primarily a differential gene expression workflow that combines human-in-the-loop AI prompting, comaprison between AI extraction and scripting, Python, R, and Snakemake reproducible workflows, and data preparation. This project investigates Alzheimer's disease (AD) with publically available RNA-seq datasets from  the NCBI Gene Expression Omnibus (GEO).

This project uses seven datasets, six for the final analysis, to compare differential gene expression between healthy donors and AD patients. DESeq2 was run independently first, then compared in a Jupyter notebook across the six studies.

---

## Study Selection

### GEO Metadata Screening

The initial dataset search in GEO identified 560 GEO Series potentially relevant to Alzheimer's disease research. This was performed in late November, 2026. The results were saved as gds_results.txt. The scripting and AI-extraction used these criteria for intial screening:

- Organism: Homo sapiens*
- Disease comparison: Alzheimer's disease versus cognitively healthy controls
- Tissue: postmortem brain tissue
- Sequencing: bulk RNA sequencing
- Availability of gene-level raw counts
- Availability of relevant sample metadata, including diagnosis, age, sex, tissue or brain region, and sample identifiers
- Independent biological donors

Age 65 and older was preferred, but was not treated as an absolute inclusion requirement.

Potential candidates underwent additional review to evaluate count availability in NCBI. Final judgment calls were made by Benjamin Wilson based on count and metadata availability.

**Scripts used for GEO discovery and screening:**

- `scripts/data_cleaning/01_retrieve_geo_metadata.py` — retrieves GEO metadata used in the initial dataset search.
- `scripts/metadata_analysis_in_R/01_GEO_extraction.R` — extracts and organizes GEO metadata for downstream screening.
- `scripts/metadata_analysis_in_R/02_study_screening.R` — performs the initial study-screening workflow.
- `scripts/metadata_analysis_in_R/03_bulk_candidate_screening.R` — evaluates candidate datasets for bulk RNA-seq eligibility.
- `scripts/metadata_analysis_in_R/04_manual_candidate_shortlist.R` — produces the second-stage candidate screening output used to organize the shortlist.


The candidate shortlist was enhanced by the AI-recommended studies based on the same criteria. The best of both worlds were merged to continue on into the data preparation steps.

### Selected Datasets

Seven accessions were chosen for the final dataset-selection stage. Six datasets were prepared for DESeq2 and included in the completed differential expression analysis. GSE184942 remained on hold because donor independence and sample-to-diagnosis mapping could not be resolved.

| GEO accession | Analysis role | Status |
|---|---|---|
| GSE125583 | Primary | Analyzed |
| GSE159699 | Primary | Analyzed |
| GSE163877 | Exploratory | Analyzed |
| GSE261817 | Primary | Analyzed |
| GSE313307 | Provisional primary | Analyzed; provisional |
| GSE53697 | Sensitivity | Analyzed; provisional |
| GSE184942 | Not included | On hold |

The distinction between primary, exploratory, and provisional datasets is important when interpreting results. These labels were given by an AI agent, but verified through the cross-study analysis by Benjamin Wilson.

---

## Data Preparation

Data preparation was performed independently for each GEO accession.

**Scripts used for data retrieval, inspection, and preparation:**

- `scripts/data_cleaning/02_download_count_files.py` — downloads count files for the selected datasets.
- `scripts/data_cleaning/03_inspect_datasets.py` — inspects dataset files and available expression data.
- `scripts/data_cleaning/04_audit_count_matrices.py` — audits count matrices for structural and numerical issues.
- `scripts/data_cleaning/05_inspect_fractional_counts.py` — examines fractional count values and documents their presence.
- `scripts/data_cleaning/06_create_sample_manifests.py` — creates standardized sample manifests from the extracted and reviewed metadata.
- `scripts/data_cleaning/07_final_deseq2_readiness_audit.py` — evaluates sample metadata and statistical design readiness.
- `scripts/data_cleaning/08_prepare_deseq2_inputs.py` — assembles and validates standardized DESeq2 input directories.

### Count Matrix Provenance

The preferred input was the original submitter-provided count matrix whenever available, rather than an independently generated NCBI count matrix.

Important dataset-specific decisions included:

- **GSE125583:** Submitter-provided raw counts assembled from individual sample files.
- **GSE159699:** STAR-derived count summaries.
- **GSE163877:** VBB-provided count data.
- **GSE261817:** Submitter-provided count matrix.
- **GSE313307:** Original raw-count CSV data. Fractional values were rounded to the nearest integer using half-up rounding.
- **GSE53697:** Original raw-count matrix. Fractional values were rounded to the nearest integer using half-up rounding.

Original source files were preserved without any additional edits. Derived integer-valued matrices were used for the two datasets were rounded due to the requirements for DESeq2, though this could have lost data.

### Standardized Inputs

Each analyzed study has a standardized input directory containing:

- `counts.tsv.gz` — gene-level count matrix.
- `metadata.tsv` — sample-level metadata.

These files are used as inputs for the DESeq2 workflow. More information can be found in the DESeq2_inputs folder.

---

## Differential Expression Analysis

Differential expression analysis was performed independently for each study using the DESeq2 R package. The analysis used negative binomial generalized linear models to evaluate differences in gene expression between AD and cognitively healthy controls.

**Script used for differential expression analysis:**

- `scripts/expression_analysis/expression_analysis.R` — runs the study-specific DESeq2 analyses, applies the configured statistical designs, and exports differential expression results and expression data.

### Statistical Design

Study-specific model designs were selected according to available metadata and sample characteristics.

| Study | Samples | Statistical design |
|---|---:|---|
| GSE125583 | 289 | `~ condition` |
| GSE159699 | 22 | `~ condition + age_years` |
| GSE163877 | 7 | `~ condition` |
| GSE261817 | 24 | `~ condition + sex` |
| GSE313307 | 202 | `~ condition + age_years + sex + infection + sequencing_plate` |
| GSE53697 | 17 | `~ condition` |

The condition variable was modeled with Control as the reference level and AD as the comparison group. This was the comparison made across all accessions.P-values were adjusted for multiple testing using the Benjamini-Hochberg procedure. Genes with an adjusted p-value below 0.05 were classified as statistically significant.

### Differential Expression Results

The completed DESeq2 analysis produced the following results:

| Study | Samples | Genes tested | Significant DEGs | Up in AD | Down in AD |
|---|---:|---:|---:|---:|---:|
| GSE125583 | 289 | 29,549 | 12,781 | 6,646 | 6,135 |
| GSE159699 | 22 | 25,202 | 1,938 | 858 | 1,080 |
| GSE163877 | 7 | 52,187 | 22 | 17 | 5 |
| GSE261817 | 24 | 42,507 | 1,475 | 689 | 786 |
| GSE313307 | 202 | 48,563 | 9,530 | 4,874 | 4,656 |
| GSE53697 | 17 | 18,611 | 0 | 0 | 0 |

These counts represent the final results from the completed streamlined analysis pipeline.

Raw DEG counts should not be interpreted as directly comparable measures of biological signal across studies. Sample size, statistical design, sequencing characteristics, tissue differences, and study-specific limitations can all influence the number of detected significant genes.

### Exported Results

The DESeq2 workflow produces the following outputs for each study:

- `differential_expression.tsv`
- `normalized_counts.tsv`
- `vst_expression.tsv`
- `sample_metadata.tsv`

Combined outputs include:

- `ALL_STUDIES_differential_expression.tsv`
- `DESeq2_study_summary.tsv`
- `analysis_settings.txt`
- `sessionInfo.txt`

---

## Cross-Study Analysis

Following the independent DESeq2 analyses, differential expression results were compared across the six studies to evaluate the consistency of AD-associated expression patterns. This can be found in `ad_final_report.ipynb`.

The cross-study analysis notebook is `ad_final_report.ipynb`. It contains the comparative analysis of the independently generated DESeq2 results and is the final report section of the last assigneemnt for this class.

---

## Workflow Automation

The project uses Snakemake to organize the data retrieval, preparation, validation, differential expression, and notebook execution steps into a reproducible workflow. It does not include the screening R scripts. Those will be run independently, although the inclusion of an AI agent must also be considered to create a shortlist identical to the one used for this project.

ad_geo is the virtual coding environment used for this project. Information can be found in the `environment.yml` file in the project root.

- `Snakefile` — defines the workflow rules, dependencies, and execution targets.
- `config.yaml` — stores project paths, selected GEO accessions, and analysis configuration.
- `config/DESEQ2_APPROVED.txt` — approval marker required by the workflow before DESeq2 execution.

---

### Running the Workflow

Activate the project environment:

```bash
conda activate ad_geo
```

Preview the workflow without executing any jobs:

```bash
snakemake -n final_analysis --cores 2 --printshellcmds
```

Run the complete final analysis workflow, including DESeq2 and the executed Jupyter report:

```bash
snakemake final_analysis --cores 2 --printshellcmds
```

To run the default workflow target, which prepares and validates the DESeq2 inputs without executing the final analysis:

```bash
snakemake --cores 2 --printshellcmds
```

The final executed report is saved as `ad_final_report.ipynb`.

## Limitations

Several limitations should be considered when interpreting the results.

### Dataset Differences

The included studies differ in sample size, brain region, sequencing methodology, sample characteristics, and available covariates. Due to the small size of these final studies that met all listed criteria, the decision was made to not exclude any furhter, but this makes a 1-1 comparison exceedinly difficult.

### Small Sample Sizes

GSE163877 contains only seven biological donors, limiting statistical power and making its results exploratory. GSE159699 and GSE53697 also have relatively small sample sizes. 

### Model Limitations

Different studies require different model designs because metadata availability and sample characteristics vary. This makes direct comparions very challenging (and it might be outside the scope of what I am capable of).