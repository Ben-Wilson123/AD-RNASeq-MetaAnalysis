from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "AD Datasets"
MANIFEST_DIR = (
    ROOT / "scripts/data_cleaning/QC/sample_metadata/manifests"
)
OUTPUT_DIR = (
    ROOT / "scripts/data_cleaning/QC/readiness_audit"
)

# Covariates are evaluated as proposed design variables.
# A rank-deficient adjusted design does not automatically invalidate
# a diagnosis-only analysis; it triggers a design review.
STUDIES = {
    "GSE125583": {
        "matrix": "GSE125583/counts/GSE125583_submitter_raw_counts.tsv.gz",
        "covariates": ["age_years", "sex"],
        "fractional_rounding_approved": False,
        "provenance_note": "Submitter-provided uniquely aligned gene read counts.",
    },
    "GSE159699": {
        "matrix": "GSE159699/counts/GSE159699_summary_count.star.txt.gz",
        "covariates": ["age_years", "sex"],
        "fractional_rounding_approved": False,
        "provenance_note": "STAR summary count matrix; primary comparison excludes young controls.",
    },
    "GSE163877": {
        "matrix": "GSE163877/counts/GSE163877_VBB_Counts.txt.gz",
        "covariates": ["age_years", "sex"],
        "fractional_rounding_approved": False,
        "provenance_note": "Small cohort; diagnosis and sex are partly confounded.",
    },
    "GSE184942": {
        "matrix": "GSE184942/counts/GSE184942_CA1_result.txt.gz",
        "covariates": [],
        "fractional_rounding_approved": False,
        "provenance_note": "HOLD: donor independence has not been established.",
    },
    "GSE261817": {
        "matrix": "GSE261817/counts/GSE261817_countmatrix.txt.gz",
        "covariates": ["sex", "batch"],
        "fractional_rounding_approved": False,
        "provenance_note": "Submitter-provided count matrix; resilient samples excluded from primary comparison.",
    },
    "GSE53697": {
        "matrix": "GSE53697/counts/GSE53697_RNAseq_AD.txt.gz",
        "covariates": [],
        "fractional_rounding_approved": True,
        "provenance_note": (
            "PROVISIONAL: accession mismatch with cited paper (GSE53699); "
            "fractional values approved for separate rounded export."
        ),
    },
    "GSE313307": {
        "matrix": "GSE313307/counts/GSE313307_raw_count.csv.gz",
        "covariates": [
            "age_years", "sex", "infection",
            "sequencing_plate", "extraction_batch"
        ],
        "fractional_rounding_approved": True,
        "provenance_note": (
            "PROVISIONAL: Salmon-derived gene-level values; paper does not "
            "specify the gene-level conversion method. Rounding approved "
            "for a separate export."
        ),
    },
}

def as_bool(value):
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"true", "1", "yes", "y"}

def clean_text(series):
    return series.astype("string").str.strip().replace(
        {"": pd.NA, "nan": pd.NA, "None": pd.NA}
    )

def read_matrix(path):
    separator = "," if ".csv" in path.name.lower() else "\t"
    return pd.read_csv(
        path,
        sep=separator,
        compression="infer",
        low_memory=False,
    )

def find_gene_column(counts):
    candidates = [
        "GeneID", "refGene", "Unnamed: 0", "geneID",
        "gene_id", "Gene", "gene"
    ]
    for candidate in candidates:
        if candidate in counts.columns:
            return candidate
    return counts.columns[0]

def design_diagnostic(primary, covariates):
    result = {
        "design_status": "NOT_EVALUATED",
        "design_n": 0,
        "design_rank": None,
        "design_columns": None,
        "residual_df": None,
        "design_missing": "",
    }

    if primary["condition"].nunique() != 2:
        result["design_status"] = "REVIEW: not exactly two diagnosis groups"
        return result

    fields = ["condition"] + [
        c for c in covariates if c in primary.columns
    ]
    design = primary[fields].copy()

    for column in design.columns:
        design[column] = clean_text(design[column])

    if "age_years" in design.columns:
        design["age_years"] = pd.to_numeric(
            design["age_years"], errors="coerce"
        )

    complete = design.dropna()
    result["design_n"] = len(complete)
    missing = design.isna().sum()
    result["design_missing"] = "; ".join(
        f"{k}={v}" for k, v in missing.items() if v > 0
    )

    if len(complete) < 3 or complete["condition"].nunique() != 2:
        result["design_status"] = (
            "REVIEW: insufficient complete cases for adjusted design"
        )
        return result

    encoded = pd.get_dummies(
        complete, drop_first=True, dtype=float
    ).astype("float64")
    encoded.insert(0, "intercept", 1.0)

    rank = int(
        np.linalg.matrix_rank(encoded.to_numpy(dtype=np.float64))
    )
    n_columns = encoded.shape[1]
    residual_df = len(encoded) - rank

    result.update({
        "design_rank": rank,
        "design_columns": n_columns,
        "residual_df": residual_df,
    })

    if rank < n_columns:
        result["design_status"] = "REVIEW: rank deficient"
    elif residual_df <= 0:
        result["design_status"] = "REVIEW: no residual degrees of freedom"
    else:
        result["design_status"] = "PASS: full rank"

    return result

def audit_study(study, config):
    print("\n" + "=" * 76)
    print(f"AUDITING {study}")
    print("=" * 76)

    matrix_path = DATA / config["matrix"]
    manifest_path = MANIFEST_DIR / f"{study}_sample_manifest.csv"

    if not matrix_path.exists():
        raise FileNotFoundError(f"Count matrix not found: {matrix_path}")
    if not manifest_path.exists():
        raise FileNotFoundError(f"Manifest not found: {manifest_path}")

    manifest = pd.read_csv(manifest_path)
    counts = read_matrix(matrix_path)

    required = {
        "study_accession", "geo_accession", "matrix_sample_id",
        "condition", "include_primary", "eligibility_status",
        "donor_id", "age_years", "sex"
    }
    missing_fields = required - set(manifest.columns)
    if missing_fields:
        raise ValueError(
            f"{study}: manifest missing fields {sorted(missing_fields)}"
        )

    if manifest["matrix_sample_id"].isna().any():
        raise ValueError(f"{study}: missing matrix_sample_id values.")
    if manifest["matrix_sample_id"].duplicated().any():
        duplicates = manifest.loc[
            manifest["matrix_sample_id"].duplicated(keep=False),
            "matrix_sample_id"
        ].tolist()
        raise ValueError(f"{study}: duplicate manifest sample IDs: {duplicates}")

    if manifest["geo_accession"].duplicated().any():
        raise ValueError(f"{study}: duplicate GEO accessions in manifest.")

    gene_column = find_gene_column(counts)
    matrix_columns = [str(c) for c in counts.columns]
    if len(matrix_columns) != len(set(matrix_columns)):
        raise ValueError(f"{study}: duplicate column names in count matrix.")

    manifest_ids = manifest["matrix_sample_id"].astype(str).tolist()
    matrix_sample_ids = set(matrix_columns) - {gene_column}
    missing_from_matrix = sorted(set(manifest_ids) - matrix_sample_ids)

    # Some matrices also contain normalized columns (RPKM/FPKM).
    # These are intentionally not part of the count manifest.
    extra_columns = sorted(matrix_sample_ids - set(manifest_ids))
    non_sample_annotation_columns = {
        "description", "gene_name", "locus", "genesymbol"
    }
    unexpected_extra = [
        c for c in extra_columns
        if (
            not c.lower().endswith(("_rpkm", "_fpkm"))
            and c.lower() not in non_sample_annotation_columns
        )
    ]

    print("Matrix dimensions:", counts.shape)
    print("Manifest samples:", len(manifest))
    print("Feature identifier column:", gene_column)
    print("Manifest samples absent from matrix:", missing_from_matrix)
    print("Additional non-count columns:", extra_columns[:20])

    if missing_from_matrix:
        raise ValueError(f"{study}: manifest/matrix sample mismatch.")
    if unexpected_extra:
        raise ValueError(
            f"{study}: unexpected matrix columns not represented in manifest: "
            f"{unexpected_extra[:20]}"
        )

    # Ensure all manifest sample IDs are present exactly once.
    if len(manifest_ids) != len(set(manifest_ids)):
        raise ValueError(f"{study}: sample IDs are not one-to-one.")

    primary_mask = manifest["include_primary"].apply(as_bool)
    primary = manifest.loc[primary_mask].copy()
    primary["condition"] = clean_text(primary["condition"])
    primary["matrix_sample_id"] = (
        primary["matrix_sample_id"].astype(str)
    )

    print("\nPrimary sample count:", len(primary))
    print("Primary group sizes:")
    print(primary["condition"].value_counts(dropna=False).to_string())

    # Only the count columns named in the manifest are selected.
    selected_ids = manifest_ids
    numeric = counts[selected_ids].apply(
        pd.to_numeric, errors="coerce"
    )

    missing_values = int(numeric.isna().sum().sum())
    negative_values = int((numeric < 0).sum().sum())
    fractional_values = int(
        (
            numeric.notna()
            & ~np.isclose(
                numeric.to_numpy(dtype=float),
                np.round(numeric.to_numpy(dtype=float)),
                atol=1e-8,
                rtol=0,
            )
        ).sum().sum()
    )

    gene_ids = counts[gene_column]
    duplicate_genes = int(gene_ids.duplicated().sum())
    missing_genes = int(gene_ids.isna().sum())

    print("\nCount-matrix checks across all manifest count columns:")
    print("Missing/non-numeric values:", missing_values)
    print("Negative values:", negative_values)
    print("Fractional values:", fractional_values)
    print("Duplicate feature IDs:", duplicate_genes)
    print("Missing feature IDs:", missing_genes)

    if fractional_values:
        if config["fractional_rounding_approved"]:
            print(
                "REVIEW: fractional values present; separate rounded export "
                "is approved, but original matrix remains unchanged."
            )
        else:
            print("FAIL: fractional values are not approved for this dataset.")

    # Library sizes use original matrix values, not rounded values.
    primary_ids = primary["matrix_sample_id"].tolist()
    primary_numeric = numeric[primary_ids] if primary_ids else numeric.iloc[:, 0:0]
    library_sizes = primary_numeric.sum(axis=0)

    if len(library_sizes):
        median_size = float(library_sizes.median())
        print("\nPrimary-sample library sizes:")
        print("Minimum:", f"{library_sizes.min():,.2f}")
        print("Median: ", f"{median_size:,.2f}")
        print("Maximum:", f"{library_sizes.max():,.2f}")
        print(
            "Minimum / median:",
            round(float(library_sizes.min() / median_size), 4)
            if median_size else "undefined"
        )

    # Donor checks: missing donor IDs trigger review, not a claim
    # that the samples are biologically duplicated.
    donors = clean_text(primary["donor_id"])
    missing_donors = int(donors.isna().sum())
    unique_donors = int(donors.nunique(dropna=True))
    duplicate_donors = int(
        donors.dropna().duplicated(keep=False).sum()
    )

    print("\nDonor identifier checks:")
    print("Primary samples:", len(primary))
    print("Non-missing donor IDs:", int(donors.notna().sum()))
    print("Unique donor IDs:", unique_donors)
    print("Missing donor IDs:", missing_donors)
    print("Samples involved in repeated donor IDs:", duplicate_donors)

    if duplicate_donors:
        print("REVIEW: repeated donor IDs require investigation.")
    elif missing_donors:
        print("REVIEW: donor identity is not fully represented in the manifest.")
    else:
        print("PASS: all primary samples have distinct donor IDs.")

    # Covariate and design-matrix diagnostics.
    design_result = design_diagnostic(
        primary, config["covariates"]
    )
    print("\nAdjusted design diagnostic:")
    for key, value in design_result.items():
        print(f"{key}: {value}")

    for covariate in config["covariates"]:
        if covariate in primary.columns:
            print(f"\nCondition by {covariate}:")
            print(
                pd.crosstab(
                    primary["condition"],
                    primary[covariate],
                    dropna=False
                ).to_string()
            )

    # Determine an audit status without hiding unresolved provenance.
    errors = []
    if missing_values:
        errors.append("missing/non-numeric count values")
    if negative_values:
        errors.append("negative count values")
    if duplicate_genes:
        errors.append("duplicate feature IDs")
    if missing_genes:
        errors.append("missing feature IDs")
    if fractional_values and not config["fractional_rounding_approved"]:
        errors.append("unapproved fractional values")
    if set(primary["condition"].dropna()) != {"AD", "Control"}:
        errors.append("primary comparison does not contain AD and Control")

    statuses = set(clean_text(manifest["eligibility_status"]).dropna())
    if "HOLD" in statuses:
        final_status = "HOLD"
    elif errors:
        final_status = "NOT_READY"
    elif "PROVISIONAL" in statuses:
        final_status = "PROVISIONAL"
    elif (
        missing_donors
        or duplicate_donors
        or not design_result["design_status"].startswith("PASS")
        or fractional_values
    ):
        final_status = "READY_WITH_LIMITATIONS"
    else:
        final_status = "READY_FOR_NEXT_REVIEW"

    print("\n" + "-" * 76)
    print("AUDIT STATUS:", final_status)
    if errors:
        print("Blocking issues:", "; ".join(errors))
    print("Provenance:", config["provenance_note"])
    print("-" * 76)

    return {
        "study_accession": study,
        "audit_status": final_status,
        "total_manifest_samples": len(manifest),
        "primary_samples": len(primary),
        "AD_samples": int((primary["condition"] == "AD").sum()),
        "Control_samples": int((primary["condition"] == "Control").sum()),
        "missing_from_matrix": len(missing_from_matrix),
        "unexpected_extra_columns": len(unexpected_extra),
        "missing_values": missing_values,
        "negative_values": negative_values,
        "fractional_values": fractional_values,
        "duplicate_feature_ids": duplicate_genes,
        "missing_feature_ids": missing_genes,
        "missing_donor_ids": missing_donors,
        "unique_donor_ids": unique_donors,
        "repeated_donor_samples": duplicate_donors,
        "design_status": design_result["design_status"],
        "design_n": design_result["design_n"],
        "design_rank": design_result["design_rank"],
        "design_columns": design_result["design_columns"],
        "residual_df": design_result["residual_df"],
        "design_missing_covariates": design_result["design_missing"],
        "fractional_rounding_approved": config[
            "fractional_rounding_approved"
        ],
        "blocking_issues": "; ".join(errors),
        "provenance_note": config["provenance_note"],
    }

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    results = []

    for study, config in STUDIES.items():
        results.append(audit_study(study, config))

    summary = pd.DataFrame(results)
    output_file = OUTPUT_DIR / "readiness_audit_summary.csv"
    summary.to_csv(output_file, index=False)

    print("\n" + "=" * 76)
    print("FINAL DESEQ2 READINESS AUDIT")
    print("=" * 76)
    print(
        summary[
            [
                "study_accession", "audit_status",
                "primary_samples", "AD_samples", "Control_samples",
                "missing_donor_ids", "fractional_values",
                "design_status"
            ]
        ].to_string(index=False)
    )
    print("\nSummary saved to:")
    print(output_file)
    print("\nNo count matrices or manifests were modified.")

if __name__ == "__main__":
    main()
