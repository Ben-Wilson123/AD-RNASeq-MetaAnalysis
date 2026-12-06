
from pathlib import Path
from datetime import datetime, timezone
import GEOparse
import pandas as pd

# ============================================================
# CONFIGURATION
# ============================================================

PROJECT_ROOT = Path(".")
METADATA_DIR = (
    PROJECT_ROOT
    / "scripts/data_cleaning/QC/sample_metadata"
)

# All seven retained GEO datasets
ACCESSIONS = [
    "GSE125583",
    "GSE159699",
    "GSE163877",
    "GSE184942",
    "GSE261817",
    "GSE53697",
    "GSE313307",
]

# Keep new retrievals separate from existing GEOquery exports
OUTPUT_DIR = METADATA_DIR / "geo_parse_brief"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

RETRIEVAL_TIME = datetime.now(timezone.utc).isoformat()


# ============================================================
# GEO METADATA RETRIEVAL
# ============================================================

retrieval_log = []

for accession in ACCESSIONS:

    print("\n" + "=" * 60)
    print(f"Retrieving {accession}")
    print("=" * 60)

    try:
        gse = GEOparse.get_GEO(
            geo=accession,
            destdir=str(OUTPUT_DIR),
            how="brief",
            include_data=False,
            silent=False
        )

        records = []

        for gsm_id, gsm in gse.gsms.items():

            row = {
                "geo_accession": gsm_id,
                "source_series": accession,
                "retrieval_time_utc": RETRIEVAL_TIME,
            }

            for key, values in gsm.metadata.items():

                if isinstance(values, list):
                    row[key] = " | ".join(
                        str(value) for value in values
                    )
                else:
                    row[key] = str(values)

            records.append(row)

        df = pd.DataFrame(records)

        output_file = (
            OUTPUT_DIR
            / f"{accession}_sample_metadata.csv"
        )

        df.to_csv(output_file, index=False)

        retrieval_log.append({
            "accession": accession,
            "status": "success",
            "samples": len(df),
            "columns": len(df.columns),
            "output_file": str(output_file),
            "error": ""
        })

        print(f"Samples retrieved: {len(df)}")
        print(f"Metadata columns: {len(df.columns)}")
        print(f"Saved: {output_file}")
        print("\nAvailable fields:")
        print(df.columns.tolist())

    except Exception as error:

        retrieval_log.append({
            "accession": accession,
            "status": "failed",
            "samples": 0,
            "columns": 0,
            "output_file": "",
            "error": str(error)
        })

        print(f"ERROR retrieving {accession}: {error}")


# ============================================================
# RETRIEVAL SUMMARY
# ============================================================

log_df = pd.DataFrame(retrieval_log)

log_file = OUTPUT_DIR / "retrieval_log.csv"
log_df.to_csv(log_file, index=False)

print("\n" + "=" * 60)
print("RETRIEVAL SUMMARY")
print("=" * 60)

print(log_df.to_string(index=False))
print(f"\nRetrieval log saved to: {log_file}")


# ============================================================
# EXISTING METADATA SOURCE INVENTORY
# ============================================================

print("\n" + "=" * 60)
print("EXISTING METADATA SOURCES")
print("=" * 60)

known_sources = [
    METADATA_DIR / "GSE125583_sample_metadata.csv",
    METADATA_DIR / "GSE159699_sample_metadata.csv",
    METADATA_DIR / "GSE163877_sample_metadata.csv",
    METADATA_DIR / "GSE184942_sample_metadata.csv",
    METADATA_DIR / "GSE261817_sample_metadata.csv",
    PROJECT_ROOT / "AD Datasets/GSE125583/metadata/SraRunTable.csv",
    PROJECT_ROOT / "AD Datasets/GSE159699/metadata/41588_2020_696_MOESM3_ESM.xlsx",
]

for path in known_sources:
    status = "FOUND" if path.exists() else "NOT FOUND"
    print(f"{status}: {path}")

print("\nMetadata retrieval process finished.")

