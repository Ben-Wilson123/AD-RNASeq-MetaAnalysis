
from pathlib import Path
import pandas as pd
import gzip
import hashlib
import tarfile

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]
DATA_DIR = PROJECT_ROOT / "AD Datasets"

# ============================================================
# 1. RECURSIVE FILE INVENTORY
# ============================================================

print("\n" + "=" * 75)
print("DATASET FILE INVENTORY")
print("=" * 75)

for path in sorted(DATA_DIR.rglob("*")):
    if path.is_file():
        size_mb = path.stat().st_size / (1024 ** 2)
        print(f"{size_mb:8.2f} MB  {path.relative_to(DATA_DIR)}")


# ============================================================
# 2. TABLE PREVIEWS
# ============================================================

files = [
    "GSE125583/counts/GSE125583_submitter_raw_counts.tsv.gz",
    "GSE125583/metadata/SraRunTable.csv",
    "GSE159699/counts/GSE159699_summary_count.star.txt",
    "GSE159699/counts/GSE159699_summary_count.star.txt.gz",
    "GSE163877/counts/GSE163877_VBB_Counts.txt.gz",
    "GSE184942/counts/GSE184942_CA1_result.txt.gz",
    "GSE261817/counts/GSE261817_countmatrix.txt.gz",
    "GSE313307/counts/GSE313307_raw_count.csv.gz",
    "GSE313307/counts/GSE313307_normalised_all_samples.csv.gz",
    "GSE53697/counts/GSE53697_RNAseq_AD.txt.gz",
]

for filename in files:
    path = DATA_DIR / filename

    print("\n" + "=" * 75)
    print("FILE:", filename)
    print("=" * 75)

    if not path.exists():
        print("NOT FOUND")
        continue

    try:
        separator = "," if ".csv" in filename else None

        df = pd.read_csv(
            path,
            sep=separator,
            engine="python" if separator is None else "c",
            nrows=5,
            compression="infer",
        )

        print("Preview dimensions:", df.shape)
        print("Columns:", df.columns.tolist())
        print(df.to_string(index=False))

    except Exception as error:
        print("ERROR:", error)


# ============================================================
# 3. GSE159699 FILE COMPARISON
# ============================================================

print("\n" + "=" * 75)
print("GSE159699 FILE COMPARISON")
print("=" * 75)

plain = DATA_DIR / "GSE159699/counts/GSE159699_summary_count.star.txt"
compressed = DATA_DIR / "GSE159699/counts/GSE159699_summary_count.star.txt.gz"

def calculate_hash(path, compressed_file):
    opener = gzip.open if compressed_file else open
    digest = hashlib.sha256()

    with opener(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()

if plain.exists() and compressed.exists():
    hash_plain = calculate_hash(plain, False)
    hash_gzip = calculate_hash(compressed, True)

    print("Identical contents:", hash_plain == hash_gzip)
else:
    print("Both files are not present.")


# ============================================================
# 4. GSE125583 ARCHIVE
# ============================================================

print("\n" + "=" * 75)
print("GSE125583 SUBMITTER ARCHIVE")
print("=" * 75)

archive_path = DATA_DIR / "GSE125583/counts/GSE125583_RAW.tar"

if archive_path.exists():
    try:
        with tarfile.open(archive_path, "r:") as archive:
            members = [m for m in archive.getmembers() if m.isfile()]

        print("Archive members:", len(members))
        print("First five files:", [m.name for m in members[:5]])

    except Exception as error:
        print("ERROR:", error)
else:
    print("Archive not found.")


print("\nINSPECTION COMPLETE")
