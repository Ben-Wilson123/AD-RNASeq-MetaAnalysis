from pathlib import Path
import re
import sys

import pandas as pd


# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "AD Datasets"
METADATA_DIR = (
    PROJECT_ROOT / "scripts" / "data_cleaning" / "QC" / "sample_metadata"
)
OUTPUT_DIR = METADATA_DIR / "manifests"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# COMMON HELPERS
# ============================================================

def read_geo(accession):
    path = METADATA_DIR / f"{accession}_sample_metadata.csv"

    if not path.exists():
        raise FileNotFoundError(f"Missing GEO metadata file: {path}")

    df = pd.read_csv(path, dtype=str, keep_default_na=False)

    if "geo_accession" not in df.columns:
        raise ValueError(
            f"{accession}: expected 'geo_accession' column. "
            f"Found: {df.columns.tolist()}"
        )

    if df["geo_accession"].duplicated().any():
        raise ValueError(f"{accession}: duplicate GEO accessions in metadata.")

    return df


def matrix_columns(accession, filename, sep="\t"):
    path = DATA_DIR / accession / "counts" / filename

    if not path.exists():
        raise FileNotFoundError(f"Missing matrix: {path}")

    header = pd.read_csv(path, sep=sep, nrows=0)

    if len(header.columns) < 2:
        raise ValueError(f"{accession}: matrix has fewer than two columns.")

    return [str(x) for x in header.columns[1:]]


def value(row, column, default=""):
    if column not in row.index:
        return default

    result = str(row[column]).strip()
    return result if result.lower() not in {"nan", "none", "na"} else default


def normalize_condition(raw):
    text = str(raw).strip().lower()

    if text in {"ad", "1", "alzheimers disease", "alzheimer's disease"}:
        return "AD"

    if text in {"control", "ctrl", "healthy", "health", "0", "nondemented"}:
        return "Control"

    if "resilien" in text:
        return "Resilient"

    if "alzheimer" in text or re.search(r"\bad\b", text):
        return "AD"

    if "control" in text or "healthy" in text or "health" in text:
        return "Control"

    return "Unresolved"


def base_record(accession, row, matrix_id, condition, include_primary,
                eligibility, mapping_method, notes=""):
    return {
        "study_accession": accession,
        "geo_accession": value(row, "geo_accession"),
        "matrix_sample_id": matrix_id,
        "condition": condition,
        "condition_raw": "",
        "include_primary": bool(include_primary),
        "eligibility_status": eligibility,
        "donor_id": "",
        "age_years": "",
        "age_group": "",
        "sex": "",
        "tissue": "",
        "batch": "",
        "infection": "",
        "sequencing_plate": "",
        "extraction_batch": "",
        "sra_run": "",
        "biosample": "",
        "sample_title": value(row, "title"),
        "sample_description": value(row, "description"),
        "mapping_method": mapping_method,
        "review_notes": notes,
    }


def validate_manifest(accession, records, expected_ids):
    manifest = pd.DataFrame(records)

    if manifest.empty:
        raise ValueError(f"{accession}: manifest is empty.")

    if manifest["geo_accession"].eq("").any():
        raise ValueError(f"{accession}: one or more samples lack a GEO accession.")

    if manifest["geo_accession"].duplicated().any():
        duplicates = manifest.loc[
            manifest["geo_accession"].duplicated(False), "geo_accession"
        ].tolist()
        raise ValueError(f"{accession}: duplicate GEO accessions: {duplicates}")

    if manifest["matrix_sample_id"].duplicated().any():
        duplicates = manifest.loc[
            manifest["matrix_sample_id"].duplicated(False), "matrix_sample_id"
        ].tolist()
        raise ValueError(f"{accession}: duplicate matrix IDs: {duplicates}")

    observed = set(manifest["matrix_sample_id"].astype(str))
    expected = set(map(str, expected_ids))

    missing = sorted(expected - observed)
    extra = sorted(observed - expected)

    if missing or extra:
        raise ValueError(
            f"{accession}: matrix/manifest mismatch.\n"
            f"Missing from manifest: {missing[:20]}\n"
            f"Unexpected in manifest: {extra[:20]}"
        )

    if len(manifest) != len(expected_ids):
        raise ValueError(
            f"{accession}: manifest rows ({len(manifest)}) do not equal "
            f"expected matrix sample count ({len(expected_ids)})."
        )

    output = OUTPUT_DIR / f"{accession}_sample_manifest.csv"
    manifest.to_csv(output, index=False)

    print(
        f"{accession}: PASS | {len(manifest)} samples | "
        f"{manifest['condition'].value_counts().to_dict()}"
    )

    return manifest


# ============================================================
# GSE125583
# Submitter counts; SRA Run Selector provides sample crosswalk.
# ============================================================

def build_gse125583():
    accession = "GSE125583"
    path = DATA_DIR / accession / "metadata" / "SraRunTable.csv"

    if not path.exists():
        raise FileNotFoundError(f"Missing SRA Run Selector table: {path}")

    sra = pd.read_csv(path, dtype=str, keep_default_na=False)

    required = [
        "GEO_Accession (exp)", "Case_ID", "Run", "BioSample",
        "AGE", "diagnosis", "sex"
    ]
    missing = [c for c in required if c not in sra.columns]

    if missing:
        raise ValueError(f"{accession}: SRA table missing columns: {missing}")

    if sra["GEO_Accession (exp)"].duplicated().any():
        raise ValueError(f"{accession}: duplicate GEO accessions in SRA table.")

    for column in ["Case_ID", "Run", "BioSample"]:
        if sra[column].eq("").any() or sra[column].duplicated().any():
            raise ValueError(
                f"{accession}: {column} is missing or not unique."
            )

    expected = matrix_columns(
        accession, "GSE125583_submitter_raw_counts.tsv.gz"
    )

    records = []

    for _, row in sra.iterrows():
        gsm = value(row, "GEO_Accession (exp)")
        raw_condition = value(row, "diagnosis")
        condition = normalize_condition(raw_condition)

        record = {
            "study_accession": accession,
            "geo_accession": gsm,
            "matrix_sample_id": gsm,
            "condition": condition,
            "condition_raw": raw_condition,
            "include_primary": condition in {"AD", "Control"},
            "eligibility_status": "INCLUDE",
            "donor_id": value(row, "Case_ID"),
            "age_years": value(row, "AGE"),
            "age_group": "",
            "sex": value(row, "sex"),
            "tissue": value(row, "tissue"),
            "batch": "",
            "infection": "",
            "sequencing_plate": "",
            "extraction_batch": "",
            "sra_run": value(row, "Run"),
            "biosample": value(row, "BioSample"),
            "sample_title": value(row, "Sample Name"),
            "sample_description": value(row, "source_name"),
            "mapping_method": "GEO_Accession (exp) exact match to matrix GSM",
            "review_notes": (
                "Submitter-provided count matrix. "
                "Case_ID used as donor identifier."
            ),
        }
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# GSE159699
# Match normalized GEO titles to full matrix labels.
# First numeric component is donor ID.
# ============================================================

def build_gse159699():
    accession = "GSE159699"
    geo = read_geo(accession)
    expected = matrix_columns(
        accession, "GSE159699_summary_count.star.txt.gz"
    )

    lookup = {}

    for _, row in geo.iterrows():
        title = value(row, "title")
        normalized = re.sub(r"\s*\[RNA-seq\]\s*$", "", title).strip()

        if not normalized:
            raise ValueError(f"{accession}: blank sample title.")

        if normalized in lookup:
            raise ValueError(f"{accession}: duplicate normalized title {normalized}")

        lookup[normalized] = row

    records = []

    for matrix_id in expected:
        if matrix_id not in lookup:
            raise ValueError(
                f"{accession}: matrix sample not found in GEO titles: {matrix_id}"
            )

        row = lookup[matrix_id]
        match = re.match(
            r"^(?P<donor>\d+)-(?P<second>\d+)(?P<suffix>[AT])-(?P<group>AD|Old|Young)$",
            matrix_id
        )

        if not match:
            raise ValueError(
                f"{accession}: could not parse matrix sample label: {matrix_id}"
            )

        donor = match.group("donor")
        group = match.group("group")

        condition = "AD" if group == "AD" else "Control"
        include = group in {"AD", "Old"}

        record = base_record(
            accession, row, matrix_id, condition, include,
            "INCLUDE",
            "Exact normalized GEO title-to-matrix label match",
            "Young controls retained in manifest but excluded from primary AD vs older-control comparison."
            if group == "Young"
            else "A/T suffix retained as a label component; its biological meaning is not inferred."
        )

        record["condition_raw"] = group
        record["donor_id"] = donor
        record["age_group"] = group if group in {"Old", "Young"} else ""
        record["review_notes"] += (
            f" Second numeric label component={match.group('second')}; "
            f"suffix={match.group('suffix')}."
        )

        records.append(record)

    manifest = validate_manifest(accession, records, expected)

    primary = manifest[manifest["include_primary"]]
    if primary["donor_id"].duplicated().any():
        raise ValueError(
            f"{accession}: duplicate donor IDs in primary samples."
        )

    return manifest


# ============================================================
# GSE163877
# Explicit GSM-to-Patient mapping; never use row order.
# ============================================================

def build_gse163877():
    accession = "GSE163877"
    geo = read_geo(accession)
    expected = matrix_columns(
        accession, "GSE163877_VBB_Counts.txt.gz"
    )

    crosswalk = {
        "GSM4989044": ("Patient1", "AD", 78.9, "F"),
        "GSM4989045": ("Patient2", "Control", 82.7, "F"),
        "GSM4989046": ("Patient3", "Control", 78.8, "F"),
        "GSM4989047": ("Patient4", "Control", 69.6, "M"),
        "GSM4989048": ("Patient5", "AD", 82.7, "F"),
        "GSM4989049": ("Patient6", "Control", 90.8, "M"),
        "GSM4989050": ("Patient7", "AD", 67.8, "F"),
    }

    by_gsm = {value(row, "geo_accession"): row for _, row in geo.iterrows()}

    if set(by_gsm) != set(crosswalk):
        raise ValueError(
            f"{accession}: GEO GSM set does not match expected explicit crosswalk.\n"
            f"GEO-only: {sorted(set(by_gsm) - set(crosswalk))}\n"
            f"Crosswalk-only: {sorted(set(crosswalk) - set(by_gsm))}"
        )

    records = []

    for gsm, (patient, condition, age, sex) in crosswalk.items():
        if patient not in expected:
            raise ValueError(
                f"{accession}: expected matrix column {patient} is missing."
            )

        row = by_gsm[gsm]
        record = base_record(
            accession, row, patient, condition, True,
            "INCLUDE",
            "Explicit GSM-to-Patient crosswalk",
            "Small cohort (3 AD, 4 controls); all AD samples female; "
            "diagnosis and sex are partly confounded. RIN reported as 1.9–2.5."
        )

        record["condition_raw"] = value(row, "title")
        record["donor_id"] = patient
        record["age_years"] = age
        record["sex"] = sex
        record["tissue"] = "Middle temporal gyrus"
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# GSE184942
# Only _count columns; donor independence unresolved.
# All samples remain on hold.
# ============================================================

def build_gse184942():
    accession = "GSE184942"
    geo = read_geo(accession)
    all_columns = matrix_columns(
        accession, "GSE184942_CA1_result.txt.gz"
    )
    expected = [c for c in all_columns if c.endswith("_count")]

    by_title = {}

    for _, row in geo.iterrows():
        title = value(row, "title")

        if title in by_title:
            raise ValueError(f"{accession}: duplicate GEO title: {title}")

        by_title[title] = row

    records = []

    for matrix_id in expected:
        sample_title = matrix_id.removesuffix("_count")

        if sample_title not in by_title:
            raise ValueError(
                f"{accession}: no GEO sample matching {sample_title}"
            )

        row = by_title[sample_title]
        raw = value(row, "tissue:ch1")
        condition = normalize_condition(raw)

        record = base_record(
            accession, row, matrix_id, condition, False,
            "HOLD",
            "Exact GEO title to _count matrix label match",
            "Donor independence has not been established. "
            "Do not include in primary DESeq2 analysis. "
            "FPKM columns are deliberately excluded."
        )

        record["condition_raw"] = raw
        record["tissue"] = "Hippocampal CA1"
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# GSE261817
# Exact GEO description-to-matrix sample ID match.
# ============================================================

def build_gse261817():
    accession = "GSE261817"
    geo = read_geo(accession)
    expected = matrix_columns(
        accession, "GSE261817_countmatrix.txt.gz"
    )

    by_description = {}

    for _, row in geo.iterrows():
        sample_id = value(row, "description")

        if not sample_id:
            raise ValueError(f"{accession}: blank description/sample ID.")

        if sample_id in by_description:
            raise ValueError(
                f"{accession}: duplicate description/sample ID: {sample_id}"
            )

        by_description[sample_id] = row

    records = []

    for matrix_id in expected:
        if matrix_id not in by_description:
            raise ValueError(
                f"{accession}: matrix sample absent from GEO descriptions: {matrix_id}"
            )

        row = by_description[matrix_id]
        raw = value(row, "condition:ch1")
        condition = normalize_condition(raw)

        record = base_record(
            accession, row, matrix_id, condition,
            condition in {"AD", "Control"},
            "INCLUDE",
            "Exact GEO description-to-matrix ID match",
            "Submitter-provided count matrix. Resilient samples retained "
            "but excluded from primary AD vs Control comparison."
        )

        record["condition_raw"] = raw
        record["sex"] = value(row, "Sex:ch1")
        record["batch"] = value(row, "batch:ch1")
        record["tissue"] = "Superior frontal gyrus"
        record["donor_id"] = matrix_id
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# GSE53697
# GEO title labels mapped explicitly to _raw matrix columns.
# Rounding approved, but original matrix is not modified here.
# ============================================================

def build_gse53697():
    accession = "GSE53697"
    geo = read_geo(accession)
    all_columns = matrix_columns(
        accession, "GSE53697_RNAseq_AD.txt.gz"
    )
    expected = [c for c in all_columns if c.endswith("_raw")]

    by_title = {}

    for _, row in geo.iterrows():
        title = value(row, "title")

        if title in by_title:
            raise ValueError(f"{accession}: duplicate GEO title: {title}")

        by_title[title] = row

    records = []

    for matrix_id in expected:
        match = re.match(r"^([CA])(\d+)_raw$", matrix_id)

        if not match:
            raise ValueError(
                f"{accession}: unexpected raw matrix column: {matrix_id}"
            )

        prefix, number = match.groups()
        title = (
            f"RNAseq_Ctrl_{number}" if prefix == "C"
            else f"RNAseq_AD_{number}"
        )

        if title not in by_title:
            raise ValueError(
                f"{accession}: GEO title not found for matrix column "
                f"{matrix_id}: expected {title}"
            )

        row = by_title[title]
        condition = "Control" if prefix == "C" else "AD"

        record = base_record(
            accession, row, matrix_id, condition, True,
            "PROVISIONAL",
            "Explicit GEO title number/prefix to raw matrix column mapping",
            "Fractional values approved for nearest-integer rounding in a "
            "separate derived matrix. Original matrix remains unchanged. "
            "Paper/accession relationship remains unresolved: cited paper "
            "reports GSE53699 while this matrix is GSE53697."
        )

        record["condition_raw"] = title
        record["tissue"] = "Dorsolateral prefrontal cortex"
        record["donor_id"] = f"{prefix}{number}"
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# GSE313307
# Parse Library name from description and characteristics.
# Rounding approved; original matrix remains unchanged.
# ============================================================

def parse_characteristics(text):
    result = {}

    for item in str(text).split("|"):
        if ":" not in item:
            continue

        key, val = item.split(":", 1)
        result[key.strip().lower()] = val.strip()

    return result


def build_gse313307():
    accession = "GSE313307"
    geo = read_geo(accession)
    expected = matrix_columns(
        accession, "GSE313307_raw_count.csv.gz", sep=","
    )

    by_library = {}

    for _, row in geo.iterrows():
        description = value(row, "description")
        match = re.search(r"Library name:\s*([A-Za-z0-9_-]+)", description)

        if not match:
            raise ValueError(
                f"{accession}: cannot extract Library name from "
                f"description: {description}"
            )

        library = match.group(1)

        if library in by_library:
            raise ValueError(
                f"{accession}: duplicate library name in GEO metadata: {library}"
            )

        by_library[library] = row

    records = []

    for matrix_id in expected:
        if matrix_id not in by_library:
            raise ValueError(
                f"{accession}: matrix library ID absent from GEO metadata: {matrix_id}"
            )

        row = by_library[matrix_id]
        chars = parse_characteristics(value(row, "characteristics_ch1"))

        raw_ad = chars.get("ad", "")
        condition = normalize_condition(raw_ad)

        record = base_record(
            accession, row, matrix_id, condition, True,
            "PROVISIONAL",
            "Library name extracted from GEO description and matched exactly",
            "Salmon-derived gene-level estimates; paper does not specify "
            "the exact gene-level aggregation procedure. Nearest-integer "
            "rounding approved for a separate derived matrix. Original "
            "fractional matrix remains unchanged."
        )

        record["condition_raw"] = chars.get("sample group", raw_ad)
        record["donor_id"] = matrix_id
        record["age_years"] = chars.get("age", "")
        record["sex"] = chars.get("gender", "")
        record["tissue"] = chars.get("tissue", "")
        record["infection"] = chars.get("infection", "")
        record["sequencing_plate"] = chars.get("sequencing plate_number", "")
        record["extraction_batch"] = chars.get("extraction batch", "")
        record["batch"] = record["sequencing_plate"]
        records.append(record)

    return validate_manifest(accession, records, expected)


# ============================================================
# RUN ALL DATASETS
# ============================================================

def main():
    builders = [
        build_gse125583,
        build_gse159699,
        build_gse163877,
        build_gse184942,
        build_gse261817,
        build_gse53697,
        build_gse313307,
    ]

    manifests = []

    for builder in builders:
        print(f"\nBuilding {builder.__name__}...")
        manifests.append(builder())

    master = pd.concat(manifests, ignore_index=True, sort=False)

    master_path = OUTPUT_DIR / "master_sample_manifest.csv"
    master.to_csv(master_path, index=False)

    summary = (
        master.groupby(
            ["study_accession", "eligibility_status", "condition", "include_primary"],
            dropna=False
        )
        .size()
        .reset_index(name="sample_count")
    )

    summary_path = OUTPUT_DIR / "manifest_QC_summary.csv"
    summary.to_csv(summary_path, index=False)

    print("\n" + "=" * 68)
    print("SAMPLE MANIFEST CREATION COMPLETE")
    print("=" * 68)
    print(f"Total samples: {len(master)}")
    print(f"Primary-eligible samples: {int(master['include_primary'].sum())}")
    print(f"Studies: {master['study_accession'].nunique()}")
    print(f"\nMaster manifest: {master_path}")
    print(f"QC summary:      {summary_path}")
    print(f"Per-study manifests: {OUTPUT_DIR}")

    print("\nPrimary-eligible sample counts by study:")
    print(
        master[master["include_primary"]]
        .groupby(["study_accession", "condition"])
        .size()
        .to_string()
    )

    print("\nEligibility status counts:")
    print(
        master.groupby(["study_accession", "eligibility_status"])
        .size()
        .to_string()
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        sys.exit(1)
