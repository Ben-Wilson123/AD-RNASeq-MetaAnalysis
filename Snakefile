
configfile: "config.yaml"

# ============================================================
# PROJECT PATHS AND CONFIGURATION
# ============================================================

QC = "scripts/data_cleaning/QC"
SAMPLE_META = f"{QC}/sample_metadata"
MANIFESTS = f"{SAMPLE_META}/manifests"
READINESS = f"{QC}/readiness_audit"

DATA = "AD Datasets"
INPUTS = "DESeq2_inputs"
RESULTS = "DESeq2_results"

DESEQ2_COMPLETE = f"{RESULTS}/.deseq2_complete"

# All seven accessions remain in manifest generation and QC.
ACCESSIONS = [
    "GSE125583",
    "GSE159699",
    "GSE163877",
    "GSE184942",
    "GSE261817",
    "GSE53697",
    "GSE313307",
]

# Preserve the six studies already used by expression_analysis.R.
ANALYSIS_STUDIES = [
    "GSE125583",
    "GSE159699",
    "GSE163877",
    "GSE261817",
    "GSE313307",
    "GSE53697",
]

MATRICES = {
    "GSE125583": f"{DATA}/GSE125583/counts/GSE125583_submitter_raw_counts.tsv.gz",
    "GSE159699": f"{DATA}/GSE159699/counts/GSE159699_summary_count.star.txt.gz",
    "GSE163877": f"{DATA}/GSE163877/counts/GSE163877_VBB_Counts.txt.gz",
    "GSE184942": f"{DATA}/GSE184942/counts/GSE184942_CA1_result.txt.gz",
    "GSE261817": f"{DATA}/GSE261817/counts/GSE261817_countmatrix.txt.gz",
    "GSE53697": f"{DATA}/GSE53697/counts/GSE53697_RNAseq_AD.txt.gz",
    "GSE313307": f"{DATA}/GSE313307/counts/GSE313307_raw_count.csv.gz",
}

MANIFEST_FILES = [
    f"{MANIFESTS}/{study}_sample_manifest.csv"
    for study in ACCESSIONS
]

ANALYSIS_INPUTS = [
    f"{INPUTS}/{study}/{filename}"
    for study in ANALYSIS_STUDIES
    for filename in ["counts.tsv.gz", "metadata.tsv"]
]

DESEQ2_OUTPUTS = [
    f"{RESULTS}/{study}/{filename}"
    for study in ANALYSIS_STUDIES
    for filename in [
        "differential_expression.tsv",
        "normalized_counts.tsv",
        "vst_expression.tsv",
        "sample_metadata.tsv",
    ]
] + [
    f"{RESULTS}/{filename}"
    for filename in [
        "ALL_STUDIES_differential_expression.tsv",
        "DESeq2_study_summary.tsv",
        "sessionInfo.txt",
        "analysis_settings.txt",
    ]
]


# ============================================================
# DEFAULT WORKFLOW TARGET
# Stops after preparation and validation.
# DESeq2 requires a separate explicit invocation.
# ============================================================

rule all:
    input:
        # Dataset diagnostics and count-matrix QC
        f"{QC}/dataset_inspection.log",
        f"{QC}/fractional_count_inspection.log",
        f"{QC}/count_matrix_QC_summary_v2.csv",
        f"{QC}/count_matrix_sample_QC_v2.csv",

        # Sample manifests
        MANIFEST_FILES,
        f"{MANIFESTS}/master_sample_manifest.csv",
        f"{MANIFESTS}/manifest_QC_summary.csv",

        # Readiness and standardized DESeq2 inputs
        f"{READINESS}/readiness_audit_summary.csv",
        ANALYSIS_INPUTS,
        f"{INPUTS}/master_preparation_summary.csv",
        f"{INPUTS}/validation_report.txt"


# ============================================================
# 1. DATASET INSPECTION
# ============================================================

rule inspect_datasets:
    input:
        datasets=expand(
            f"{DATA}/{{study}}",
            study=ACCESSIONS,
        ),
        script="scripts/data_cleaning/03_inspect_datasets.py"
    output:
        f"{QC}/dataset_inspection.log"
    shell:
        """
        python {input.script} > {output} 2>&1
        """


# ============================================================
# 2. COUNT MATRIX QC
# ============================================================

rule audit_count_matrices:
    input:
        matrices=list(MATRICES.values()),
        normalized=f"{DATA}/GSE313307/counts/GSE313307_normalised_all_samples.csv.gz",
        script="scripts/data_cleaning/04_audit_count_matrices.py"
    output:
        f"{QC}/count_matrix_QC_summary_v2.csv",
        f"{QC}/count_matrix_sample_QC_v2.csv"
    shell:
        """
        python {input.script}
        """


# ============================================================
# 3. FRACTIONAL COUNT DIAGNOSTICS
# ============================================================

rule inspect_fractional_counts:
    input:
        gse53697=MATRICES["GSE53697"],
        gse313307=MATRICES["GSE313307"],
        script="scripts/data_cleaning/05_inspect_fractional_counts.py"
    output:
        f"{QC}/fractional_count_inspection.log"
    shell:
        """
        python {input.script} > {output} 2>&1
        """


# ============================================================
# 4. SAMPLE MANIFEST GENERATION
# ============================================================

rule create_sample_manifests:
    input:
        metadata=[
            f"{SAMPLE_META}/{study}_sample_metadata.csv"
            for study in ACCESSIONS
        ],
        matrices=list(MATRICES.values()),
        supplementary=f"{DATA}/GSE125583/metadata/SraRunTable.csv",
        script="scripts/data_cleaning/06_create_sample_manifests.py"
    output:
        manifests=MANIFEST_FILES,
        master=f"{MANIFESTS}/master_sample_manifest.csv",
        summary=f"{MANIFESTS}/manifest_QC_summary.csv"
    shell:
        """
        python {input.script}
        """


# ============================================================
# 5. FINAL DESEQ2 READINESS AUDIT
# ============================================================

rule readiness_audit:
    input:
        matrices=list(MATRICES.values()),
        manifests=MANIFEST_FILES,
        master=f"{MANIFESTS}/master_sample_manifest.csv",
        script="scripts/data_cleaning/07_final_deseq2_readiness_audit.py"
    output:
        f"{READINESS}/readiness_audit_summary.csv"
    shell:
        """
        python {input.script}
        """


# ============================================================
# 6. STANDARDIZED DESEQ2 INPUT PREPARATION
# ============================================================

rule prepare_deseq2_inputs:
    input:
        matrices=[
            MATRICES[study]
            for study in ANALYSIS_STUDIES
        ],
        manifests=[
            f"{MANIFESTS}/{study}_sample_manifest.csv"
            for study in ANALYSIS_STUDIES
        ],
        readiness=f"{READINESS}/readiness_audit_summary.csv",
        script="scripts/data_cleaning/08_prepare_deseq2_inputs.py"
    output:
        prepared=ANALYSIS_INPUTS,
        summary=f"{INPUTS}/master_preparation_summary.csv",
        validation=f"{INPUTS}/validation_report.txt"
    shell:
        """
        python {input.script}
        """


# ============================================================
# 7. DESEQ2 EXECUTION
# Requires explicit approval marker.
# ============================================================

rule run_deseq2:
    input:
        prepared=ANALYSIS_INPUTS,
        summary=f"{INPUTS}/master_preparation_summary.csv",
        validation=f"{INPUTS}/validation_report.txt",
        approval=config["approval"]["deseq2_marker"],
        script="scripts/expression_analysis/expression_analysis.R"
    output:
        results=DESEQ2_OUTPUTS,
        complete=DESEQ2_COMPLETE
    shell:
        """
        Rscript {input.script}
        touch {output.complete}
        """


# ============================================================
# 8. FINAL REPORT
# Uses the existing, completed notebook.
# Does not execute or overwrite it.
# ============================================================

rule final_report:
    input:
        results=[
            f"{RESULTS}/ALL_STUDIES_differential_expression.tsv",
            f"{RESULTS}/DESeq2_study_summary.tsv",
        ],
        complete=DESEQ2_COMPLETE,
        report=config["analysis"]["executed_notebook"]


# ============================================================
# 9. EXPLICIT FINAL ANALYSIS TARGET
# Invoke with: snakemake final_analysis
# ============================================================

rule final_analysis:
    input:
        rules.final_report.input