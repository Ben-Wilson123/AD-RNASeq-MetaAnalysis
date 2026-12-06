
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(".")
DATA_DIR = PROJECT_ROOT / "AD Datasets"
QC_DIR = PROJECT_ROOT / "scripts/data_cleaning/QC"

QC_DIR.mkdir(parents=True, exist_ok=True)

# Fractional-count detection uses absolute tolerance only.
# rtol=0 is explicitly applied in fractional_value_mask().
FRACTIONAL_TOLERANCE = 1e-8

MATRICES = {
    "GSE125583": {
        "file": "GSE125583/counts/GSE125583_submitter_raw_counts.tsv.gz",
        "gene_column": "GeneID",
        "selection": "all_after_id",
        "provenance": "Submitter-provided uniquely aligning read counts",
        "role": "Preferred DESeq2 candidate",
    },
    "GSE159699": {
        "file": "GSE159699/counts/GSE159699_summary_count.star.txt.gz",
        "gene_column": "refGene",
        "selection": "all_after_id",
        "provenance": "Submitter-provided count matrix; verify methods",
        "role": "Count matrix",
    },
    "GSE163877": {
        "file": "GSE163877/counts/GSE163877_VBB_Counts.txt.gz",
        "gene_column": "Unnamed: 0",
        "selection": "all_after_id",
        "provenance": "Submitter-provided count matrix; featureCounts/Rsubread",
        "role": "Count matrix",
    },
    "GSE184942": {
        "file": "GSE184942/counts/GSE184942_CA1_result.txt.gz",
        "gene_column": "gene_id",
        "selection": "suffix",
        "selection_value": "_count",
        "provenance": "Submitter-provided count columns; verify methods",
        "role": "Provisional; donor independence unresolved",
    },
    "GSE261817": {
        "file": "GSE261817/counts/GSE261817_countmatrix.txt.gz",
        "gene_column": "Unnamed: 0",
        "selection": "all_after_id",
        "provenance": "Submitter-provided STAR/HTSeq raw read counts",
        "role": "Preferred DESeq2 candidate",
    },
    "GSE53697": {
        "file": "GSE53697/counts/GSE53697_RNAseq_AD.txt.gz",
        "gene_column": "GeneID",
        "selection": "contains",
        "selection_value": "_raw",
        "provenance": "Fractional values; rounding approved; original matrix retained",
        "role": "Fractional counts; separate rounded matrix planned",
    },
    "GSE313307_raw": {
        "file": "GSE313307/counts/GSE313307_raw_count.csv.gz",
        "gene_column": "Unnamed: 0",
        "selection": "all_after_id",
        "provenance": "Salmon-derived gene-level estimates; rounding approved",
        "role": "Fractional counts; separate rounded matrix planned",
    },
    "GSE313307_normalised": {
        "file": "GSE313307/counts/GSE313307_normalised_all_samples.csv.gz",
        "gene_column": "Unnamed: 0",
        "selection": "none",
        "provenance": "Normalized expression; not a DESeq2 count input",
        "role": "Reference only",
    },
}

SUMMARY_FILE = QC_DIR / "count_matrix_QC_summary_v2.csv"
SAMPLE_QC_FILE = QC_DIR / "count_matrix_sample_QC_v2.csv"


# ============================================================
# MATRIX LOADING
# ============================================================

def load_matrix(path):
    filename = path.name.lower()

    if filename.endswith((".csv", ".csv.gz")):
        separator = ","
    else:
        separator = "\t"

    return pd.read_csv(
        path,
        sep=separator,
        compression="infer",
        low_memory=False,
    )


# ============================================================
# COLUMN SELECTION
# ============================================================

def select_count_columns(df, config):
    selection = config["selection"]
    columns = list(df.columns[1:])

    if selection == "all_after_id":
        return columns

    if selection == "contains":
        value = config["selection_value"].lower()
        return [
            column for column in columns
            if value in str(column).lower()
        ]

    if selection == "suffix":
        value = config["selection_value"].lower()
        return [
            column for column in columns
            if str(column).lower().endswith(value)
        ]

    if selection == "none":
        return []

    raise ValueError(f"Unknown selection rule: {selection}")


# ============================================================
# FRACTIONAL-VALUE DETECTION
# ============================================================

def fractional_value_mask(values):
    """
    Identify numeric values that differ from their nearest integer.

    Uses absolute tolerance only:
        atol = FRACTIONAL_TOLERANCE
        rtol = 0

    Missing values are not classified as fractional.
    Works with pandas Series and DataFrames.
    """

    close_to_integer = np.isclose(
        values,
        np.round(values),
        atol=FRACTIONAL_TOLERANCE,
        rtol=0,
    )

    return values.notna() & ~close_to_integer


# ============================================================
# MATRIX AUDIT
# ============================================================

def audit_matrix(label, config):
    path = DATA_DIR / config["file"]

    print("\n" + "=" * 85)
    print(f"AUDITING: {label}")
    print("=" * 85)
    print("File:", path)
    print("Role:", config["role"])
    print("Provenance:", config["provenance"])

    if not path.exists():
        print("ERROR: FILE NOT FOUND")
        return None, []

    try:
        df = load_matrix(path)
    except Exception as error:
        print("ERROR READING FILE:", error)
        return None, []

    if df.empty or len(df.columns) < 2:
        print("ERROR: Empty matrix or insufficient columns")
        return None, []

    print("Dimensions:", df.shape)

    # --------------------------------------------------------
    # Feature identifiers
    # --------------------------------------------------------

    gene_col = df.columns[0]
    expected_gene_col = config["gene_column"]

    gene_ids = df[gene_col].astype("string").str.strip()

    missing_ids = int(
        (gene_ids.isna() | gene_ids.eq("")).sum()
    )

    duplicate_ids = int(
        gene_ids[
            gene_ids.notna() & gene_ids.ne("")
        ].duplicated().sum()
    )

    print("\nFEATURE IDENTIFIERS")
    print("Observed identifier column:", gene_col)
    print("Expected identifier column:", expected_gene_col)
    print(
        "Identifier column matches expectation:",
        str(gene_col) == expected_gene_col,
    )
    print("Missing identifiers:", missing_ids)
    print("Duplicate identifiers:", duplicate_ids)
    print("Unique identifiers:", gene_ids.nunique())

    # --------------------------------------------------------
    # Empty columns
    # --------------------------------------------------------

    empty_columns = [
        str(column)
        for column in df.columns
        if df[column].isna().all()
    ]

    print("\nENTIRELY EMPTY COLUMNS")
    print("Number:", len(empty_columns))

    if empty_columns:
        print(empty_columns)

    # --------------------------------------------------------
    # Count-column selection
    # --------------------------------------------------------

    selected = select_count_columns(df, config)

    print("\nCOUNT-COLUMN SELECTION")
    print("Selection rule:", config["selection"])
    print("Selected columns:", len(selected))
    print(selected)

    summary = {
        "label": label,
        "file": str(path),
        "role": config["role"],
        "provenance": config["provenance"],
        "rows": len(df),
        "columns": len(df.columns),
        "gene_column": str(gene_col),
        "expected_gene_column": expected_gene_col,
        "gene_column_matches_expectation": (
            str(gene_col) == expected_gene_col
        ),
        "missing_gene_ids": missing_ids,
        "duplicate_gene_ids": duplicate_ids,
        "unique_gene_ids": gene_ids.nunique(),
        "empty_columns": len(empty_columns),
        "selected_columns": len(selected),
        "fractional_tolerance": FRACTIONAL_TOLERANCE,
        "fractional_relative_tolerance": 0,
    }

    sample_results = []

    if not selected:
        print("\nNo count columns selected.")
        return summary, sample_results

    # --------------------------------------------------------
    # Numeric validation
    # --------------------------------------------------------

    raw_values = df[selected]

    numeric_values = raw_values.apply(
        pd.to_numeric,
        errors="coerce",
    )

    missing = int(raw_values.isna().sum().sum())

    nonnumeric = int(
        (
            raw_values.notna()
            & numeric_values.isna()
        ).sum().sum()
    )

    negative = int(
        (numeric_values < 0).sum().sum()
    )

    fractional_mask = fractional_value_mask(numeric_values)
    fractional = int(fractional_mask.sum().sum())

    valid_values = numeric_values.stack()

    minimum = (
        valid_values.min()
        if len(valid_values)
        else np.nan
    )

    maximum = (
        valid_values.max()
        if len(valid_values)
        else np.nan
    )

    integer_valued = fractional == 0

    print("\nNUMERICAL VALIDATION")
    print("Missing values:", missing)
    print("Nonnumeric values:", nonnumeric)
    print("Negative values:", negative)
    print("Fractional values:", fractional)
    print("Fractional tolerance:", FRACTIONAL_TOLERANCE)
    print("Relative tolerance: 0")
    print("Minimum:", minimum)
    print("Maximum:", maximum)
    print("All values integer-valued:", integer_valued)

    summary.update({
        "missing_values": missing,
        "nonnumeric_values": nonnumeric,
        "negative_values": negative,
        "fractional_values": fractional,
        "minimum": minimum,
        "maximum": maximum,
        "integer_valued": integer_valued,
        "nonnegative": negative == 0,
    })

    # --------------------------------------------------------
    # Per-sample quality control
    # --------------------------------------------------------

    print("\nPER-SAMPLE QUALITY CONTROL")

    for column in selected:
        raw_sample = raw_values[column]
        sample = numeric_values[column]

        sample_missing = int(raw_sample.isna().sum())

        sample_nonnumeric = int(
            (raw_sample.notna() & sample.isna()).sum()
        )

        sample_negative = int((sample < 0).sum())

        sample_fractional = int(
            fractional_value_mask(sample).sum()
        )

        valid_sample = sample.dropna()

        library_size = valid_sample.sum()
        zero_count = int((valid_sample == 0).sum())

        zero_fraction = (
            zero_count / len(valid_sample)
            if len(valid_sample) > 0
            else np.nan
        )

        sample_results.append({
            "label": label,
            "sample_column": str(column),
            "library_size": library_size,
            "zero_count_genes": zero_count,
            "zero_count_fraction": zero_fraction,
            "missing_values": sample_missing,
            "nonnumeric_values": sample_nonnumeric,
            "negative_values": sample_negative,
            "fractional_values": sample_fractional,
            "numeric_values": len(valid_sample),
            "fractional_tolerance": FRACTIONAL_TOLERANCE,
        })

        print(
            f"{column}: "
            f"library_size={library_size:,.2f}, "
            f"zero_fraction={zero_fraction:.4f}, "
            f"fractional={sample_fractional}"
        )

    return summary, sample_results


# ============================================================
# GSE313307 RAW VS NORMALIZED COMPARISON
# ============================================================

def compare_gse313307():
    raw_path = (
        DATA_DIR
        / "GSE313307/counts/GSE313307_raw_count.csv.gz"
    )

    norm_path = (
        DATA_DIR
        / "GSE313307/counts/GSE313307_normalised_all_samples.csv.gz"
    )

    if not raw_path.exists() or not norm_path.exists():
        print("\nGSE313307 RAW VS NORMALIZED COMPARISON")
        print("Comparison skipped: one or both files are missing.")
        return

    try:
        raw = load_matrix(raw_path)
        norm = load_matrix(norm_path)
    except Exception as error:
        print("\nGSE313307 comparison could not be completed:", error)
        return

    raw_samples = list(raw.columns[1:])
    norm_samples = list(norm.columns[1:])

    raw_features = list(raw.iloc[:, 0])
    norm_features = list(norm.iloc[:, 0])

    print("\nGSE313307 RAW vs NORMALIZED COMPARISON")
    print("-" * 60)

    print("Same sample count:", len(raw_samples) == len(norm_samples))
    print(
        "Same sample IDs, ignoring order:",
        set(raw_samples) == set(norm_samples),
    )
    print(
        "Same sample IDs, same order:",
        raw_samples == norm_samples,
    )

    print(
        "Raw-only sample IDs:",
        len(set(raw_samples) - set(norm_samples)),
    )
    print(
        "Normalized-only sample IDs:",
        len(set(norm_samples) - set(raw_samples)),
    )

    print(
        "Same feature count:",
        len(raw_features) == len(norm_features),
    )
    print(
        "Same feature IDs, ignoring order:",
        set(raw_features) == set(norm_features),
    )
    print(
        "Same feature IDs, same order:",
        raw_features == norm_features,
    )

    print("Raw feature count:", len(raw_features))
    print("Normalized feature count:", len(norm_features))


# ============================================================
# MAIN
# ============================================================

def main():
    matrix_results = []
    sample_results = []

    for label, config in MATRICES.items():
        summary, samples = audit_matrix(label, config)

        if summary is not None:
            matrix_results.append(summary)

        sample_results.extend(samples)

    if matrix_results:
        pd.DataFrame(matrix_results).to_csv(
            SUMMARY_FILE,
            index=False,
        )

        print("\nMatrix summary saved:", SUMMARY_FILE)

    if sample_results:
        pd.DataFrame(sample_results).to_csv(
            SAMPLE_QC_FILE,
            index=False,
        )

        print("Per-sample QC saved:", SAMPLE_QC_FILE)

    compare_gse313307()

    print("\nAUDIT COMPLETE")


if __name__ == "__main__":
    main()