
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(".")
DATA_DIR = PROJECT_ROOT / "AD Datasets"

DATASETS = {
    "GSE53697": {
        "path": (
            DATA_DIR
            / "GSE53697/counts/GSE53697_RNAseq_AD.txt.gz"
        ),
        "separator": "\t",
        "selection": "contains_raw",
        "rounding_decision": "pending",
    },
    "GSE313307": {
        "path": (
            DATA_DIR
            / "GSE313307/counts/GSE313307_raw_count.csv.gz"
        ),
        "separator": ",",
        "selection": "all_after_id",
        "rounding_decision": "approved",
    },
}

TOLERANCE = 1e-8


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def load_matrix(path, separator):
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")

    return pd.read_csv(
        path,
        sep=separator,
        compression="infer",
        low_memory=False,
    )


def select_sample_columns(df, selection):
    if selection == "contains_raw":
        return [
            col for col in df.columns
            if "_raw" in str(col).lower()
        ]

    if selection == "all_after_id":
        return list(df.columns[1:])

    raise ValueError(f"Unknown selection rule: {selection}")


def inspect_dataset(label, config):
    print("\n" + "=" * 75)
    print(f"FRACTIONAL COUNT INSPECTION: {label}")
    print("=" * 75)

    df = load_matrix(
        config["path"],
        config["separator"],
    )

    sample_columns = select_sample_columns(
        df,
        config["selection"],
    )

    if not sample_columns:
        raise ValueError(
            f"No sample columns selected for {label}"
        )

    values = df[sample_columns].apply(
        pd.to_numeric,
        errors="coerce",
    )

    if values.isna().any().any():
        raise ValueError(
            f"{label} contains missing or nonnumeric values. "
            "Resolve these before interpreting fractional counts."
        )

    array = values.to_numpy(dtype=float)

    if not np.isfinite(array).all():
        raise ValueError(
            f"{label} contains non-finite values."
        )

    fractional_mask = ~np.isclose(
        array,
        np.round(array),
        atol=TOLERANCE,
        rtol=0,
    )

    fractional_count = int(fractional_mask.sum())
    total_entries = int(array.size)

    fractional_percentage = (
        100 * fractional_count / total_entries
    )

    print("Matrix dimensions:", df.shape)
    print("Selected sample columns:", len(sample_columns))
    print("Total numeric entries:", total_entries)
    print("Fractional entries:", fractional_count)
    print(
        "Fractional percentage:",
        round(fractional_percentage, 4),
    )

    # --------------------------------------------------------
    # SAMPLE-LEVEL FRACTIONAL VALUE STATISTICS
    # --------------------------------------------------------

    print("\nSAMPLE-LEVEL FRACTIONAL VALUE SUMMARY")

    sample_results = []

    for index, sample in enumerate(sample_columns):
        sample_values = array[:, index]
        sample_fractional = fractional_mask[:, index]

        count = int(sample_fractional.sum())

        sample_results.append({
            "sample": sample,
            "total_entries": len(sample_values),
            "fractional_entries": count,
            "fractional_percentage": (
                100 * count / len(sample_values)
            ),
            "library_size_before_rounding": (
                sample_values.sum()
            ),
        })

    sample_summary = pd.DataFrame(sample_results)

    print(
        sample_summary.to_string(
            index=False,
            float_format=lambda x: f"{x:,.4f}",
        )
    )

    # --------------------------------------------------------
    # EXAMPLE FRACTIONAL VALUES
    # --------------------------------------------------------

    fractional_positions = np.argwhere(fractional_mask)

    print("\nFIRST 15 FRACTIONAL VALUES")

    for row_index, col_index in fractional_positions[:15]:
        print(
            f"Feature row {row_index}; "
            f"Sample {sample_columns[col_index]}; "
            f"Value {array[row_index, col_index]}"
        )

    # --------------------------------------------------------
    # ROUNDING IMPACT
    # --------------------------------------------------------

    rounded = np.rint(array)

    changed_mask = ~np.isclose(
        array,
        rounded,
        atol=TOLERANCE,
        rtol=0,
    )

    before_totals = array.sum(axis=0)
    after_totals = rounded.sum(axis=0)

    total_before = float(array.sum())
    total_after = float(rounded.sum())

    absolute_total_change = abs(
        total_after - total_before
    )

    percentage_total_change = (
        100 * absolute_total_change / total_before
        if total_before != 0
        else np.nan
    )

    print("\nROUNDING IMPACT (DIAGNOSTIC ONLY)")
    print("Rounding decision:", config["rounding_decision"])
    print("Entries changed:", int(changed_mask.sum()))
    print(
        "Maximum absolute entry-level change:",
        float(np.abs(array - rounded).max()),
    )
    print("Total before rounding:", total_before)
    print("Total after rounding:", total_after)
    print("Absolute total change:", absolute_total_change)
    print(
        "Percentage total change:",
        percentage_total_change,
    )

    print("\nPER-SAMPLE TOTAL COUNT COMPARISON")

    for index, sample in enumerate(sample_columns):
        print(
            f"{sample}: "
            f"before={before_totals[index]:,.2f}; "
            f"after={after_totals[index]:,.0f}; "
            f"difference={after_totals[index] - before_totals[index]:,.2f}"
        )

    print("\nValue distribution:")
    print(values.describe().to_string())

    return sample_summary


# ============================================================
# MAIN
# ============================================================

if __name__ == "__main__":

    for label, config in DATASETS.items():
        inspect_dataset(label, config)

    print("\n" + "=" * 75)
    print("FRACTIONAL COUNT INSPECTION COMPLETE")
    print("=" * 75)
    print("Original matrices were not modified.")
