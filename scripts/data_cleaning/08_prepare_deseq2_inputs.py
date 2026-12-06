
from pathlib import Path
import json
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]

DATA_DIR = PROJECT_ROOT / "AD Datasets"

MANIFEST_DIR = (
    PROJECT_ROOT
    / "scripts/data_cleaning/QC/sample_metadata/manifests"
)

OUTPUT_DIR = PROJECT_ROOT / "DESeq2_inputs"

SUMMARY_FILE = OUTPUT_DIR / "master_preparation_summary.csv"
VALIDATION_FILE = OUTPUT_DIR / "validation_report.txt"


# ============================================================
# STUDY CONFIGURATION
#
# Primary designs and sensitivity designs are evaluated
# independently. None is approved automatically.
#
# Do not modify original count matrices or manifests.
# ============================================================

STUDIES = {
    "GSE125583": {
        "matrix": "GSE125583/counts/GSE125583_submitter_raw_counts.tsv.gz",
        "separator": "\t",
        "gene_column": "GeneID",
        "rounding": False,
        "analysis_role": "PRIMARY",
        "design_terms": ["condition"],
        "sensitivity_designs": [
            {
                "name": "age_and_sex_adjusted",
                "terms": ["condition", "age_years", "sex"],
                "review_note": (
                    "Adjusted sensitivity analysis. One primary sample "
                    "has missing age and sex, so this design uses fewer "
                    "samples than the primary design."
                ),
            }
        ],
        "provenance": (
            "Submitter-provided uniquely aligned gene read counts."
        ),
        "review_notes": (
            "One primary sample has missing age and sex. "
            "All 289 primary samples are retained in the export. "
            "Five AD participants are younger than 65; they are retained."
        ),
    },

    "GSE159699": {
        "matrix": "GSE159699/counts/GSE159699_summary_count.star.txt.gz",
        "separator": "\t",
        "gene_column": "refGene",
        "rounding": False,
        "analysis_role": "PRIMARY",
        "design_terms": ["condition", "age_years"],
        "sensitivity_designs": [
            {
                "name": "age_and_sex_adjusted",
                "terms": ["condition", "age_years", "sex"],
                "review_note": (
                    "Sex-adjusted sensitivity analysis. Sex is not included "
                    "in the primary design because only two participants "
                    "are female."
                ),
            }
        ],
        "provenance": (
            "STAR summary count matrix; primary comparison uses "
            "12 AD and 10 older controls."
        ),
        "review_notes": (
            "Eight young controls are excluded from the primary "
            "comparison but documented in the exclusion file. "
            "The primary design adjusts for age; sex adjustment is "
            "reserved for sensitivity analysis."
        ),
    },

    "GSE163877": {
        "matrix": "GSE163877/counts/GSE163877_VBB_Counts.txt.gz",
        "separator": "\t",
        "gene_column": "Unnamed: 0",
        "rounding": False,
        "analysis_role": "EXPLORATORY",
        "design_terms": ["condition"],
        "sensitivity_designs": [],
        "provenance": (
            "Study-provided gene count matrix; explicit GSM-to-Patient "
            "crosswalk."
        ),
        "review_notes": (
            "Only seven donors. Very low reported RIN and partial "
            "diagnosis/sex confounding. Exploratory interpretation. "
            "Do not treat an adjusted model as a reliable sensitivity "
            "analysis for this dataset."
        ),
    },

    "GSE261817": {
        "matrix": "GSE261817/counts/GSE261817_countmatrix.txt.gz",
        "separator": "\t",
        "gene_column": None,
        "rounding": False,
        "analysis_role": "PRIMARY",
        "design_terms": ["condition", "sex"],
        "sensitivity_designs": [
            {
                "name": "batch_adjusted",
                "terms": ["condition", "sex", "batch"],
                "review_note": (
                    "Batch-adjusted sensitivity analysis. Batch is "
                    "imbalanced between diagnosis groups, with only "
                    "one control in Batch B. Interpret cautiously."
                ),
            }
        ],
        "provenance": (
            "Submitter-provided count matrix. Resilient samples "
            "are excluded from the primary comparison."
        ),
        "review_notes": (
            "Sex is balanced across diagnosis groups. Batch A contains "
            "6 AD and 11 controls; Batch B contains 6 AD and 1 control. "
            "The single Batch B control is retained. Batch adjustment "
            "is reserved for sensitivity analysis."
        ),
    },

    "GSE313307": {
        "matrix": "GSE313307/counts/GSE313307_raw_count.csv.gz",
        "separator": ",",
        "gene_column": None,
        "rounding": True,
        "analysis_role": "PROVISIONAL_PRIMARY",
        "design_terms": [
            "condition",
            "age_years",
            "sex",
            "infection",
            "sequencing_plate",
        ],
        "sensitivity_designs": [
            {
                "name": "extraction_batch_adjusted",
                "terms": [
                    "condition",
                    "age_years",
                    "sex",
                    "infection",
                    "sequencing_plate",
                    "extraction_batch",
                ],
                "review_note": (
                    "Adds extraction batch to the primary candidate "
                    "design. Extraction batch has multiple levels "
                    "containing only one diagnosis group; inspect "
                    "rank and complete-case diagnostics carefully."
                ),
            }
        ],
        "provenance": (
            "Salmon-derived gene-level values. Exact gene-level "
            "aggregation procedure is not documented in the paper. "
            "Nearest-integer rounding approved for a separate export."
        ),
        "review_notes": (
            "Infection is a central study factor. Batch and sequencing "
            "plate are identical variables; sequencing_plate is retained "
            "and batch is not separately included. Extraction batches "
            "partially confound diagnosis and are evaluated in a separate "
            "sensitivity design. Review the biological contrast and "
            "batch structure before model approval."
        ),
    },

    "GSE53697": {
        "matrix": "GSE53697/counts/GSE53697_RNAseq_AD.txt.gz",
        "separator": "\t",
        "gene_column": "GeneID",
        "rounding": True,
        "analysis_role": "SENSITIVITY",
        "design_terms": ["condition"],
        "sensitivity_designs": [],
        "provenance": (
            "Fractional values approved for separate nearest-integer "
            "rounding. Cited paper reports GSE53699, while the "
            "matrix under review is GSE53697."
        ),
        "review_notes": (
            "Accession/provenance discrepancy remains unresolved. "
            "Use as a sensitivity dataset, not unquestioned primary evidence."
        ),
    },
}


# GSE184942 is deliberately not included in STUDIES.
# Its manifest remains HOLD pending donor verification.


# ============================================================
# GENERAL HELPERS
# ============================================================

def clean_text(series):
    return (
        series.astype("string")
        .str.strip()
        .replace({
            "": pd.NA,
            "nan": pd.NA,
            "None": pd.NA,
            "NA": pd.NA,
        })
    )


def as_bool(value):
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {
        "true", "1", "yes", "y"
    }


def read_matrix(path, separator):
    return pd.read_csv(
        path,
        sep=separator,
        compression="infer",
        low_memory=False,
    )


def detect_gene_column(matrix, configured_column):
    if configured_column is not None:
        if configured_column not in matrix.columns:
            raise ValueError(
                f"Configured gene column '{configured_column}' "
                f"not found. Available columns: "
                f"{matrix.columns.tolist()[:15]}"
            )

        return configured_column

    # For matrices without a configured name, use the first column.
    return matrix.columns[0]


def json_safe(value):
    if pd.isna(value):
        return None

    if isinstance(value, (np.integer,)):
        return int(value)

    if isinstance(value, (np.floating,)):
        return float(value)

    if isinstance(value, (np.bool_,)):
        return bool(value)

    return value


def write_text(path, content):
    path.write_text(content, encoding="utf-8")


# ============================================================
# DESIGN DIAGNOSTICS
# ============================================================

def make_design_matrix(metadata, terms):
    """
    Construct a diagnostic design matrix.

    Checks:
      - Required covariates
      - Complete-case sample count
      - Representation of both diagnosis groups
      - Categorical variable level counts
      - Matrix rank
      - Residual degrees of freedom

    This is a diagnostic only. The final DESeq2 model
    will still be constructed and reviewed in R.
    """

    fields = list(dict.fromkeys(terms))

    missing_fields = [
        field for field in fields
        if field not in metadata.columns
    ]

    if missing_fields:
        raise ValueError(
            f"Design covariates absent from metadata: {missing_fields}"
        )

    design = metadata[fields].copy()

    for column in design.columns:
        design[column] = clean_text(design[column])

    if "age_years" in design.columns:
        design["age_years"] = pd.to_numeric(
            design["age_years"],
            errors="coerce"
        )

    complete = design.dropna()

    result = {
        "formula": "~ " + " + ".join(terms),
        "n_total": len(design),
        "n_complete": len(complete),
        "missing_by_variable": {
            str(k): int(v)
            for k, v in design.isna().sum().items()
        },
        "rank": None,
        "columns": None,
        "residual_df": None,
        "status": "NOT_EVALUATED",
    }

    if len(complete) == 0:
        result["status"] = "REVIEW_REQUIRED: no complete cases"
        return result

    if "condition" not in complete.columns:
        result["status"] = "FAIL: condition absent from design"
        return result

    if set(complete["condition"].dropna()) != {"AD", "Control"}:
        result["status"] = (
            "REVIEW_REQUIRED: both diagnosis groups not represented "
            "among complete cases"
        )
        return result

    encoded_parts = []

    for column in complete.columns:
        if column == "age_years":
            numeric = pd.to_numeric(
                complete[column],
                errors="coerce"
            )

            if numeric.isna().any():
                result["status"] = (
                    "REVIEW_REQUIRED: invalid numeric age values"
                )
                return result

            encoded_parts.append(
                numeric.to_numpy(dtype=float).reshape(-1, 1)
            )

        else:
            categorical = complete[column].astype(str)

            categories = sorted(categorical.unique())

            if len(categories) < 2:
                result["status"] = (
                    f"REVIEW_REQUIRED: {column} has fewer than "
                    "two observed levels"
                )
                return result

            encoded = pd.get_dummies(
                pd.Categorical(
                    categorical,
                    categories=categories
                ),
                drop_first=True,
                dtype=float,
            )

            encoded_parts.append(
                encoded.to_numpy(dtype=float)
            )

    matrix_parts = [
        np.ones((len(complete), 1), dtype=float)
    ] + encoded_parts

    design_matrix = np.column_stack(matrix_parts)

    rank = int(np.linalg.matrix_rank(design_matrix))
    n_columns = int(design_matrix.shape[1])
    residual_df = int(len(complete) - rank)

    result.update({
        "rank": rank,
        "columns": n_columns,
        "residual_df": residual_df,
    })

    if rank < n_columns:
        result["status"] = "REVIEW_REQUIRED: rank deficient"

    elif residual_df <= 0:
        result["status"] = (
            "REVIEW_REQUIRED: no residual degrees of freedom"
        )

    else:
        result["status"] = "PASS: full rank"

    return result


def evaluate_sensitivity_designs(metadata, sensitivity_configs):
    """
    Evaluate each sensitivity design independently.

    A sensitivity design never replaces the primary design.
    All sensitivity designs remain unapproved.
    """

    results = []

    for sensitivity in sensitivity_configs:
        diagnostic = make_design_matrix(
            metadata,
            sensitivity["terms"]
        )

        results.append({
            "name": sensitivity["name"],
            "formula": diagnostic["formula"],
            "terms": sensitivity["terms"],
            "diagnostic": diagnostic,
            "review_note": sensitivity["review_note"],
            "approved": False,
        })

    return results


# ============================================================
# STUDY ASSEMBLY
# ============================================================

def assemble_study(study, config):
    print("\n" + "=" * 76)
    print(f"PREPARING {study}")
    print("=" * 76)

    matrix_path = DATA_DIR / config["matrix"]

    manifest_path = (
        MANIFEST_DIR / f"{study}_sample_manifest.csv"
    )

    if not matrix_path.exists():
        raise FileNotFoundError(matrix_path)

    if not manifest_path.exists():
        raise FileNotFoundError(manifest_path)

    study_output = OUTPUT_DIR / study
    study_output.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(
        manifest_path,
        dtype={"matrix_sample_id": str},
    )

    required_manifest_columns = [
        "study_accession",
        "geo_accession",
        "matrix_sample_id",
        "condition",
        "include_primary",
        "eligibility_status",
        "donor_id",
        "age_years",
        "sex",
    ]

    missing_manifest_columns = [
        c for c in required_manifest_columns
        if c not in manifest.columns
    ]

    if missing_manifest_columns:
        raise ValueError(
            f"{study}: missing manifest columns: "
            f"{missing_manifest_columns}"
        )

    if manifest["matrix_sample_id"].isna().any():
        raise ValueError(f"{study}: missing matrix sample IDs.")

    manifest["matrix_sample_id"] = (
        manifest["matrix_sample_id"].astype(str).str.strip()
    )

    if manifest["matrix_sample_id"].duplicated().any():
        raise ValueError(f"{study}: duplicate matrix sample IDs.")

    # A study marked HOLD must never be exported.
    eligibility = set(
        clean_text(manifest["eligibility_status"]).dropna()
    )

    if "HOLD" in eligibility:
        raise ValueError(
            f"{study}: manifest contains HOLD status. "
            "This study must not be exported."
        )

    matrix = read_matrix(
        matrix_path,
        config["separator"]
    )

    if matrix.columns.duplicated().any():
        raise ValueError(f"{study}: duplicate matrix column names.")

    gene_column = detect_gene_column(
        matrix,
        config["gene_column"]
    )

    matrix[gene_column] = (
        matrix[gene_column].astype("string").str.strip()
    )

    if matrix[gene_column].isna().any():
        raise ValueError(f"{study}: missing gene identifiers.")

    if matrix[gene_column].eq("").any():
        raise ValueError(f"{study}: empty gene identifiers.")

    if matrix[gene_column].duplicated().any():
        raise ValueError(f"{study}: duplicate gene identifiers.")

    manifest_ids = manifest["matrix_sample_id"].tolist()

    missing_from_matrix = sorted(
        set(manifest_ids) - set(matrix.columns.astype(str))
    )

    if missing_from_matrix:
        raise ValueError(
            f"{study}: manifest samples absent from matrix: "
            f"{missing_from_matrix[:20]}"
        )

    primary_mask = manifest["include_primary"].apply(as_bool)
    primary = manifest.loc[primary_mask].copy()

    primary["condition"] = clean_text(primary["condition"])

    if primary.empty:
        raise ValueError(f"{study}: no primary samples selected.")

    if primary["condition"].isna().any():
        raise ValueError(
            f"{study}: primary samples have missing diagnosis labels."
        )

    observed_conditions = set(primary["condition"])

    if observed_conditions != {"AD", "Control"}:
        raise ValueError(
            f"{study}: expected AD and Control; observed "
            f"{sorted(observed_conditions)}"
        )

    # Only primary samples are exported.
    sample_ids = primary["matrix_sample_id"].tolist()

    # Extract gene IDs and the selected sample columns.
    source_counts = matrix[sample_ids].copy()

    numeric = source_counts.apply(
        pd.to_numeric,
        errors="coerce"
    )

    if numeric.isna().any().any():
        raise ValueError(
            f"{study}: missing or nonnumeric count values."
        )

    values = numeric.to_numpy(dtype=np.float64)

    if not np.isfinite(values).all():
        raise ValueError(
            f"{study}: infinite or non-finite count values."
        )

    if (values < 0).any():
        raise ValueError(f"{study}: negative count values.")

    fractional_mask = ~np.isclose(
        values,
        np.round(values),
        atol=1e-8,
        rtol=0,
    )

    fractional_count = int(fractional_mask.sum())

    if fractional_count and not config["rounding"]:
        raise ValueError(
            f"{study}: {fractional_count} fractional values found, "
            "but rounding is not approved."
        )

    if fractional_count:
        # Explicit nonnegative nearest-integer, half-up rounding.
        values = np.floor(values + 0.5)

    if not np.equal(values, np.floor(values)).all():
        raise ValueError(
            f"{study}: exported values are not integer-valued."
        )

    if (values > np.iinfo(np.int64).max).any():
        raise ValueError(f"{study}: count exceeds int64 range.")

    exported_counts = pd.DataFrame(
        values.astype(np.int64),
        columns=sample_ids,
    )

    exported_counts.insert(
        0,
        "gene_id",
        matrix[gene_column].astype(str).to_numpy(),
    )

    # --------------------------------------------------------
    # Gene annotations
    # --------------------------------------------------------

    # Every sample in the full manifest is a sample column,
    # including samples excluded from the primary comparison.
    all_manifest_sample_ids = set(
        manifest["matrix_sample_id"].astype(str)
    )

    # Known expression-value columns are not gene annotations.
    expression_suffixes = (
        "_rpkm",
        "_fpkm",
        "_tpm",
        "_cpm",
    )

    annotation_columns = []

    for column in matrix.columns:
        column = str(column)

        if column == gene_column:
            continue

        if column in all_manifest_sample_ids:
            continue

        if column.lower().endswith(expression_suffixes):
            continue

        annotation_columns.append(column)

    annotation_path = None

    if annotation_columns:
        annotations = matrix[
            [gene_column] + annotation_columns
        ].copy()

        annotations = annotations.rename(
            columns={gene_column: "gene_id"}
        )

        annotation_path = (
            study_output / "gene_annotations.tsv"
        )

        annotations.to_csv(
            annotation_path,
            sep="\t",
            index=False,
        )

        print(
            "Gene annotation columns:",
            annotation_columns
        )

    else:
        print("Gene annotations: none")

    # --------------------------------------------------------
    # Standardized metadata
    # --------------------------------------------------------

    metadata = primary.copy()

    metadata = metadata.rename(columns={
        "matrix_sample_id": "sample_id",
    })

    # Normalize sex labels conservatively.
    # Unknown/unrecognized values are retained for review.
    if "sex" in metadata.columns:
        sex_map = {
            "m": "Male",
            "male": "Male",
            "f": "Female",
            "female": "Female",
        }

        original_sex = clean_text(metadata["sex"])

        metadata["sex"] = (
            original_sex.str.lower()
            .map(sex_map)
            .fillna(original_sex)
        )

    metadata["age_years"] = pd.to_numeric(
        metadata["age_years"],
        errors="coerce"
    )

    metadata["study_accession"] = study
    metadata["analysis_role"] = config["analysis_role"]

    # Ensure a consistent set of common metadata columns.
    common_columns = [
        "sample_id",
        "study_accession",
        "geo_accession",
        "donor_id",
        "condition",
        "age_years",
        "age_group",
        "sex",
        "tissue",
        "batch",
        "infection",
        "sequencing_plate",
        "extraction_batch",
        "include_primary",
        "analysis_role",
        "eligibility_status",
        "condition_raw",
        "sample_title",
        "sample_description",
        "mapping_method",
        "review_notes",
    ]

    for column in common_columns:
        if column not in metadata.columns:
            metadata[column] = pd.NA

    # Common fields first; preserve any additional study-specific fields.
    additional_columns = [
        c for c in metadata.columns
        if c not in common_columns
    ]

    metadata = metadata[
        common_columns + additional_columns
    ]

    # Reorder metadata to exactly match count columns.
    metadata = (
        metadata.set_index("sample_id")
        .loc[sample_ids]
        .reset_index()
    )

    # --------------------------------------------------------
    # Excluded sample record
    # --------------------------------------------------------

    excluded = manifest.loc[~primary_mask].copy()

    excluded_path = study_output / "excluded_samples.tsv"

    excluded.to_csv(
        excluded_path,
        sep="\t",
        index=False,
    )

    # --------------------------------------------------------
    # Write standardized files
    # --------------------------------------------------------

    counts_path = study_output / "counts.tsv.gz"
    metadata_path = study_output / "metadata.tsv"

    exported_counts.to_csv(
        counts_path,
        sep="\t",
        index=False,
        compression="gzip",
    )

    metadata.to_csv(
        metadata_path,
        sep="\t",
        index=False,
    )

    # --------------------------------------------------------
    # Design configuration
    # --------------------------------------------------------

    # Primary candidate design.
    design = make_design_matrix(
        metadata,
        config["design_terms"]
    )

    # Evaluate sensitivity candidates independently.
    # They do not change the primary design or sample export.
    sensitivity_designs = evaluate_sensitivity_designs(
        metadata,
        config["sensitivity_designs"]
    )

    design_config = {
        "study_accession": study,
        "analysis_role": config["analysis_role"],
        "count_file": "counts.tsv.gz",
        "metadata_file": "metadata.tsv",
        "gene_id_column": "gene_id",
        "sample_id_column": "sample_id",
        "condition_column": "condition",
        "reference_condition": "Control",
        "comparison_condition": "AD",
        "contrast": ["condition", "AD", "Control"],
        "design_formula": design["formula"],
        "design_terms": config["design_terms"],
        "design_approved": False,
        "design_approval_note": (
            "Requires explicit review and approval before DESeq2."
        ),
        "design_diagnostic": design,
        "sensitivity_designs": sensitivity_designs,
        "rounding_applied": bool(fractional_count),
        "rounding_method": (
            "Nearest integer, half-up; floor(x + 0.5)"
            if fractional_count else "None"
        ),
        "fractional_values_in_source": fractional_count,
        "provenance": config["provenance"],
        "review_notes": config["review_notes"],
        "created_utc": datetime.now(timezone.utc).isoformat(),
    }

    config_path = study_output / "design_config.json"

    with open(config_path, "w", encoding="utf-8") as handle:
        json.dump(
            design_config,
            handle,
            indent=2,
            default=json_safe,
        )

    # --------------------------------------------------------
    # Read-back validation
    # --------------------------------------------------------

    readback_counts = pd.read_csv(
        counts_path,
        sep="\t",
        compression="infer",
        low_memory=False,
    )

    readback_metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        low_memory=False,
    )

    readback_values = readback_counts[sample_ids].to_numpy(
        dtype=np.float64
    )

    count_samples = readback_counts.columns[1:].tolist()

    metadata_samples = (
        readback_metadata["sample_id"].astype(str).tolist()
    )

    checks = {
        "count_file_exists": counts_path.exists(),
        "metadata_file_exists": metadata_path.exists(),
        "design_config_exists": config_path.exists(),
        "gene_annotations_file_exists": (
            annotation_path.exists()
            if annotation_path else True
        ),
        "count_metadata_sample_order_match": (
            count_samples == metadata_samples
        ),
        "sample_ids_unique": (
            len(metadata_samples) == len(set(metadata_samples))
        ),
        "gene_ids_unique": (
            readback_counts["gene_id"].is_unique
        ),
        "counts_numeric": bool(
            np.isfinite(readback_values).all()
        ),
        "counts_nonnegative": bool(
            (readback_values >= 0).all()
        ),
        "counts_integer": bool(
            np.equal(
                readback_values,
                np.floor(readback_values)
            ).all()
        ),
        "both_conditions_present": (
            set(readback_metadata["condition"]) == {"AD", "Control"}
        ),
        "metadata_sample_count_matches": (
            len(readback_metadata)
            == len(readback_counts.columns) - 1
        ),
        "primary_donor_ids_complete": (
            clean_text(metadata["donor_id"]).notna().all()
        ),
        "primary_donor_ids_unique": (
            clean_text(metadata["donor_id"]).nunique()
            == len(metadata)
        ),
    }

    failed_checks = [
        name for name, passed in checks.items()
        if not passed
    ]

    technical_status = (
        "PASS" if not failed_checks else "FAIL"
    )

    # --------------------------------------------------------
    # Review status
    # --------------------------------------------------------

    review_reasons = []

    if not checks["primary_donor_ids_complete"]:
        review_reasons.append("Missing donor identifiers")

    if not checks["primary_donor_ids_unique"]:
        review_reasons.append("Repeated donor identifiers")

    if design["status"] != "PASS: full rank":
        review_reasons.append(
            "Primary design diagnostic: " + design["status"]
        )

    if not design_config["design_approved"]:
        review_reasons.append("Primary design not explicitly approved")

    if config["analysis_role"] in {
        "PROVISIONAL_PRIMARY",
        "SENSITIVITY",
        "EXPLORATORY",
    }:
        review_reasons.append(
            "Study has provisional, sensitivity, or exploratory designation"
        )

    if fractional_count:
        review_reasons.append(
            f"{fractional_count} source fractional values were rounded"
        )

    if config["review_notes"]:
        review_reasons.append(config["review_notes"])

    for sensitivity in sensitivity_designs:
        diagnostic = sensitivity["diagnostic"]

        if diagnostic["status"] != "PASS: full rank":
            review_reasons.append(
                f"Sensitivity design '{sensitivity['name']}': "
                f"{diagnostic['status']}"
            )

    overall_status = (
        "FAIL" if technical_status == "FAIL"
        else "REVIEW_REQUIRED" if review_reasons
        else "PASS"
    )

    # --------------------------------------------------------
    # Study report
    # --------------------------------------------------------

    group_sizes = (
        metadata["condition"]
        .value_counts()
        .to_dict()
    )

    report_lines = [
        f"DESeq2 INPUT PREPARATION REPORT: {study}",
        "=" * 72,
        f"Created UTC: {design_config['created_utc']}",
        "",
        f"Source matrix: {matrix_path}",
        f"Source manifest: {manifest_path}",
        "",
        f"Analysis role: {config['analysis_role']}",
        f"Primary samples exported: {len(metadata)}",
        f"Excluded samples: {len(excluded)}",
        f"Diagnosis groups: {group_sizes}",
        "",
        f"Source matrix dimensions: {matrix.shape}",
        f"Exported count dimensions: {exported_counts.shape}",
        f"Gene identifier column: {gene_column}",
        f"Source fractional values: {fractional_count}",
        f"Rounding applied: {bool(fractional_count)}",
        "",
        "PRIMARY DESIGN DIAGNOSTIC",
        "-" * 72,
        f"Formula: {design['formula']}",
        f"Complete cases: {design['n_complete']}/{design['n_total']}",
        f"Missing by variable: {design['missing_by_variable']}",
        f"Rank: {design['rank']}",
        f"Columns: {design['columns']}",
        f"Residual df: {design['residual_df']}",
        f"Status: {design['status']}",
        "Approved: False",
        "",
        "SENSITIVITY DESIGN DIAGNOSTICS",
        "-" * 72,
    ]

    if sensitivity_designs:
        for sensitivity in sensitivity_designs:
            diagnostic = sensitivity["diagnostic"]

            report_lines.extend([
                "",
                f"Name: {sensitivity['name']}",
                f"Formula: {sensitivity['formula']}",
                (
                    f"Complete cases: {diagnostic['n_complete']}/"
                    f"{diagnostic['n_total']}"
                ),
                (
                    "Missing by variable: "
                    f"{diagnostic['missing_by_variable']}"
                ),
                f"Rank: {diagnostic['rank']}",
                f"Columns: {diagnostic['columns']}",
                f"Residual df: {diagnostic['residual_df']}",
                f"Status: {diagnostic['status']}",
                f"Approved: {sensitivity['approved']}",
                f"Review note: {sensitivity['review_note']}",
            ])

    else:
        report_lines.append("No sensitivity designs configured.")

    report_lines.extend([
        "",
        "TECHNICAL VALIDATION",
        "-" * 72,
    ])

    report_lines.extend(
        f"{'PASS' if passed else 'FAIL'}: {name}"
        for name, passed in checks.items()
    )

    report_lines.extend([
        "",
        f"Technical status: {technical_status}",
        f"Overall status: {overall_status}",
        "",
        "REVIEW ITEMS",
        "-" * 72,
    ])

    if review_reasons:
        report_lines.extend(
            f"- {reason}" for reason in review_reasons
        )
    else:
        report_lines.append("None.")

    report_lines.extend([
        "",
        "PROVENANCE",
        "-" * 72,
        config["provenance"],
        "",
        "STUDY NOTES",
        "-" * 72,
        config["review_notes"],
        "",
        "OUTPUT FILES",
        "-" * 72,
        "counts.tsv.gz",
        "metadata.tsv",
        "design_config.json",
        "excluded_samples.tsv",
        "preparation_report.txt",
    ])

    if annotation_path:
        report_lines.append("gene_annotations.tsv")

    report_path = study_output / "preparation_report.txt"

    write_text(
        report_path,
        "\n".join(report_lines) + "\n"
    )

    print("Primary samples:", len(metadata))
    print("Diagnosis groups:", group_sizes)
    print("Fractional source values:", fractional_count)
    print("Primary design:", design["formula"])
    print("Primary design status:", design["status"])

    for sensitivity in sensitivity_designs:
        print(
            "Sensitivity design:",
            sensitivity["name"],
            "|",
            sensitivity["formula"],
            "|",
            sensitivity["diagnostic"]["status"],
        )

    print("Technical status:", technical_status)
    print("Overall status:", overall_status)

    if failed_checks:
        print("Failed checks:", failed_checks)

    sensitivity_summary = "; ".join(
        (
            f"{item['name']}={item['diagnostic']['status']}"
            f" (n={item['diagnostic']['n_complete']})"
        )
        for item in sensitivity_designs
    )

    return {
        "study_accession": study,
        "analysis_role": config["analysis_role"],
        "primary_samples": len(metadata),
        "excluded_samples": len(excluded),
        "AD_samples": int(
            (metadata["condition"] == "AD").sum()
        ),
        "Control_samples": int(
            (metadata["condition"] == "Control").sum()
        ),
        "fractional_source_values": fractional_count,
        "rounding_applied": bool(fractional_count),
        "technical_status": technical_status,
        "design_formula": design["formula"],
        "design_status": design["status"],
        "design_n_complete": design["n_complete"],
        "design_rank": design["rank"],
        "design_columns": design["columns"],
        "residual_df": design["residual_df"],
        "design_approved": False,
        "sensitivity_designs": sensitivity_summary,
        "overall_status": overall_status,
        "failed_checks": "; ".join(failed_checks),
        "review_items": "; ".join(review_reasons),
        "output_directory": str(study_output),
    }


# ============================================================
# MASTER VALIDATION REPORT
# ============================================================

def write_master_report(results, skipped):
    lines = [
        "MASTER DESEQ2 INPUT PREPARATION REPORT",
        "=" * 76,
        f"Created UTC: {datetime.now(timezone.utc).isoformat()}",
        "",
        f"Datasets assembled: "
        f"{sum(r['technical_status'] != 'FAIL' for r in results)}",
        f"Datasets failed: "
        f"{sum(r['technical_status'] == 'FAIL' for r in results)}",
        f"Datasets skipped: {len(skipped)}",
        "",
        "DATASET SUMMARY",
        "-" * 76,
    ]

    for result in results:
        lines.append(
            f"{result['study_accession']}: "
            f"{result['overall_status']} | "
            f"{result['primary_samples']} primary samples | "
            f"{result['design_formula']}"
        )

        if result["sensitivity_designs"]:
            lines.append(
                "  Sensitivity: " + result["sensitivity_designs"]
            )

        if result["review_items"]:
            lines.append(
                "  Review: " + result["review_items"]
            )

        if result["failed_checks"]:
            lines.append(
                "  Failed: " + result["failed_checks"]
            )

    lines.extend([
        "",
        "SKIPPED DATASETS",
        "-" * 76,
    ])

    if skipped:
        lines.extend(
            f"{study}: {reason}"
            for study, reason in skipped.items()
        )
    else:
        lines.append("None.")

    lines.extend([
        "",
        "INTERPRETATION",
        "-" * 76,
        "PASS means technical validation passed and no review items remain.",
        "REVIEW_REQUIRED means files were assembled, but design or",
        "provenance approval remains outstanding.",
        "FAIL means one or more technical validation checks failed.",
        "",
        "Primary and sensitivity designs are diagnostic candidates only.",
        "No design is approved automatically by this script.",
        "A sensitivity design does not replace the primary design.",
        "",
        "No original count matrices or sample manifests were modified.",
        "No DESeq2 models were fitted by this script.",
    ])

    write_text(
        VALIDATION_FILE,
        "\n".join(lines) + "\n"
    )


# ============================================================
# MAIN
# ============================================================

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    results = []
    skipped = {}

    for study, config in STUDIES.items():
        try:
            result = assemble_study(study, config)
            results.append(result)

        except Exception as exc:
            print(f"\nFAIL: {study}: {exc}")

            skipped[study] = str(exc)

            results.append({
                "study_accession": study,
                "analysis_role": config["analysis_role"],
                "primary_samples": 0,
                "excluded_samples": 0,
                "AD_samples": 0,
                "Control_samples": 0,
                "fractional_source_values": None,
                "rounding_applied": False,
                "technical_status": "FAIL",
                "design_formula": "",
                "design_status": "NOT_EVALUATED",
                "design_n_complete": 0,
                "design_rank": None,
                "design_columns": None,
                "residual_df": None,
                "design_approved": False,
                "sensitivity_designs": "",
                "overall_status": "FAIL",
                "failed_checks": str(exc),
                "review_items": "",
                "output_directory": str(OUTPUT_DIR / study),
            })

    # GSE184942 is deliberately held.
    skipped["GSE184942"] = (
        "HOLD: donor independence and GEO-to-PTB mapping unresolved."
    )

    summary = pd.DataFrame(results)
    summary.to_csv(SUMMARY_FILE, index=False)

    write_master_report(results, skipped)

    print("\n" + "=" * 76)
    print("DESEQ2 INPUT PREPARATION COMPLETE")
    print("=" * 76)

    print(
        summary[
            [
                "study_accession",
                "primary_samples",
                "technical_status",
                "design_status",
                "overall_status",
            ]
        ].to_string(index=False)
    )

    print("\nOutput directory:")
    print(OUTPUT_DIR)

    print("\nMaster summary:")
    print(SUMMARY_FILE)

    print("\nValidation report:")
    print(VALIDATION_FILE)

    print("\nOriginal matrices and manifests were not modified.")
    print("No DESeq2 models were fitted.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nFATAL ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
