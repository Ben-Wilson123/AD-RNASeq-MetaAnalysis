#!/usr/bin/env python3

"""
02_download_count_files.py

Download and validate the selected Alzheimer's disease GEO count-data files.

Features:
- Downloads into AD Datasets/{GSE}/counts/
- Checks the GEO FTP directory for each expected file
- Supports --dry-run and --force
- Downloads to a temporary .part file before replacing a destination
- Validates gzip and tar archives
- Records file size and SHA-256
- Appends results to a persistent CSV log

Run from the project root:
    python scripts/data_cleaning/02_download_count_files.py

Preview:
    python scripts/data_cleaning/02_download_count_files.py --dry-run

Force re-download:
    python scripts/data_cleaning/02_download_count_files.py --force
"""

from pathlib import Path
from datetime import datetime, timezone
from html.parser import HTMLParser
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError
import argparse
import csv
import gzip
import hashlib
import tarfile
import time


# ============================================================
# PROJECT PATHS
# ============================================================

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[1]

DATA_DIR = PROJECT_ROOT / "AD Datasets"
LOG_DIR = SCRIPT_DIR / "QC"
LOG_FILE = LOG_DIR / "count_download_log.csv"


# ============================================================
# EXPECTED GEO SUPPLEMENTARY FILES
# ============================================================

FILES = {
    "GSE125583": [
        "GSE125583_RAW.tar",
    ],
    "GSE159699": [
        "GSE159699_summary_count.star.txt.gz",
    ],
    "GSE163877": [
        "GSE163877_VBB_Counts.txt.gz",
    ],
    "GSE184942": [
        "GSE184942_CA1_result.txt.gz",
    ],
    "GSE261817": [
        "GSE261817_countmatrix.txt.gz",
    ],
    "GSE313307": [
        "GSE313307_raw_count.csv.gz",
        "GSE313307_normalised_all_samples.csv.gz",
    ],
    "GSE53697": [
        "GSE53697_RNAseq_AD.txt.gz",
    ],
}

USER_AGENT = "AD-GEO-RNAseq-project/1.0"
CHUNK_SIZE = 1024 * 1024
PAUSE_SECONDS = 0.5


# ============================================================
# GEO FTP DIRECTORY HELPERS
# ============================================================

class LinkParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = set()

    def handle_starttag(self, tag, attrs):
        if tag.lower() == "a":
            for key, value in attrs:
                if key.lower() == "href" and value:
                    self.links.add(value.split("/")[-1])


def get_geo_series_directory(accession):
    """
    Example:
        GSE125583 -> GSE125nnn
        GSE261817 -> GSE261nnn
    """
    number = accession.replace("GSE", "")
    group = number[:-3] + "nnn"
    return (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/"
        f"GSE{group}/{accession}/suppl/"
    )


def get_directory_files(directory_url):
    request = Request(
        directory_url,
        headers={"User-Agent": USER_AGENT},
    )

    with urlopen(request, timeout=60) as response:
        html = response.read().decode("utf-8", errors="replace")

    parser = LinkParser()
    parser.feed(html)
    return parser.links


# ============================================================
# FILE VALIDATION AND CHECKSUMS
# ============================================================

def sha256_file(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        while True:
            chunk = handle.read(CHUNK_SIZE)
            if not chunk:
                break
            digest.update(chunk)

    return digest.hexdigest()


def validate_file(path):
    """
    Validate supported archive/compression formats.

    Returns:
        (True, "valid ...") or (False, error message)
    """
    if not path.exists():
        return False, "file does not exist"

    if path.stat().st_size == 0:
        return False, "file is empty"

    try:
        if path.name.endswith(".tar"):
            with tarfile.open(path, mode="r:") as archive:
                members = archive.getmembers()

                if not members:
                    return False, "tar archive contains no members"

            return True, f"valid tar archive ({len(members)} members)"

        if path.name.endswith(".gz"):
            with gzip.open(path, "rb") as handle:
                while handle.read(CHUNK_SIZE):
                    pass

            return True, "valid gzip stream"

        return True, "non-compressed file; existence and size checked"

    except Exception as error:
        return False, f"validation failed: {error}"


# ============================================================
# DOWNLOAD
# ============================================================

def download_file(url, destination):
    temporary_path = destination.with_name(
        destination.name + ".part"
    )

    if temporary_path.exists():
        temporary_path.unlink()

    request = Request(
        url,
        headers={"User-Agent": USER_AGENT},
    )

    try:
        with urlopen(request, timeout=120) as response:
            expected_size = response.headers.get("Content-Length")
            expected_size = (
                int(expected_size) if expected_size else None
            )

            downloaded_size = 0

            with temporary_path.open("wb") as output:
                while True:
                    chunk = response.read(CHUNK_SIZE)
                    if not chunk:
                        break

                    output.write(chunk)
                    downloaded_size += len(chunk)

        if expected_size is not None and downloaded_size != expected_size:
            raise IOError(
                f"Content-Length mismatch: expected {expected_size:,}, "
                f"received {downloaded_size:,}"
            )

        valid, message = validate_file(temporary_path)

        if not valid:
            raise IOError(message)

        # Replace destination only after successful validation.
        temporary_path.replace(destination)

        return downloaded_size, message

    except Exception:
        if temporary_path.exists():
            temporary_path.unlink()
        raise


# ============================================================
# LOGGING
# ============================================================

LOG_FIELDS = [
    "timestamp_utc",
    "accession",
    "filename",
    "url",
    "status",
    "size_bytes",
    "sha256",
    "validation",
    "message",
]


def append_log(record):
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    write_header = not LOG_FILE.exists() or LOG_FILE.stat().st_size == 0

    with LOG_FILE.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=LOG_FIELDS)

        if write_header:
            writer.writeheader()

        writer.writerow(record)


def make_record(accession, filename, url, status,
                path=None, validation="", message=""):
    size = ""
    checksum = ""

    if path is not None and path.exists():
        size = path.stat().st_size
        checksum = sha256_file(path)

    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "accession": accession,
        "filename": filename,
        "url": url,
        "status": status,
        "size_bytes": size,
        "sha256": checksum,
        "validation": validation,
        "message": message,
    }


# ============================================================
# MAIN
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description="Download and validate selected GEO count files."
    )

    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Report planned actions without downloading files.",
    )

    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-download files even if a local copy already exists.",
    )

    args = parser.parse_args()

    print("=" * 72)
    print("GEO COUNT-FILE DOWNLOAD AND VALIDATION")
    print("=" * 72)
    print(f"Project root: {PROJECT_ROOT}")
    print(f"Data directory: {DATA_DIR}")
    print(f"Log file: {LOG_FILE}")
    print(f"Dry run: {args.dry_run}")
    print(f"Force: {args.force}")

    totals = {
        "downloaded": 0,
        "validated_existing": 0,
        "invalid_existing": 0,
        "missing_remote": 0,
        "failed": 0,
        "dry_run": 0,
    }

    for accession, filenames in FILES.items():
        print(f"\n{'=' * 72}")
        print(accession)
        print("=" * 72)

        directory_url = get_geo_series_directory(accession)

        try:
            remote_files = get_directory_files(directory_url)
        except Exception as error:
            print(f"Could not retrieve GEO directory listing: {error}")

            for filename in filenames:
                destination = (
                    DATA_DIR / accession / "counts" / filename
                )
                url = directory_url + filename

                if destination.exists():
                    valid, validation = validate_file(destination)
                    status = (
                        "validated_existing"
                        if valid else "invalid_existing"
                    )
                    totals[
                        "validated_existing" if valid
                        else "invalid_existing"
                    ] += 1

                    record = make_record(
                        accession, filename, url, status,
                        destination, validation,
                        f"Remote listing unavailable: {error}",
                    )
                else:
                    totals["failed"] += 1
                    record = make_record(
                        accession, filename, url, "failed",
                        message=f"Remote listing unavailable: {error}",
                    )

                append_log(record)
                print(f"{filename}: {record['status']}")

            continue

        for filename in filenames:
            destination = (
                DATA_DIR / accession / "counts" / filename
            )
            url = directory_url + filename

            print(f"\nFile: {filename}")

            if filename not in remote_files:
                print("  Not found in current GEO FTP directory.")

                if destination.exists():
                    valid, validation = validate_file(destination)
                    status = (
                        "validated_existing_not_in_listing"
                        if valid else "invalid_existing_not_in_listing"
                    )
                    totals[
                        "validated_existing" if valid
                        else "invalid_existing"
                    ] += 1

                    record = make_record(
                        accession, filename, url, status,
                        destination, validation,
                        "Local file exists but was not found in remote listing.",
                    )
                else:
                    totals["missing_remote"] += 1
                    record = make_record(
                        accession, filename, url, "missing_remote",
                        message="File absent from remote listing and local disk.",
                    )

                append_log(record)
                print(f"  Status: {record['status']}")
                continue

            if destination.exists() and not args.force:
                valid, validation = validate_file(destination)

                if valid:
                    totals["validated_existing"] += 1
                    status = "validated_existing"
                    message = "Existing local file passed integrity validation."
                else:
                    totals["invalid_existing"] += 1
                    status = "invalid_existing"
                    message = (
                        "Existing local file failed validation. "
                        "Use --force to replace it."
                    )

                record = make_record(
                    accession, filename, url, status,
                    destination, validation, message,
                )
                append_log(record)

                print(f"  Status: {status}")
                print(f"  Validation: {validation}")
                print(f"  Size: {destination.stat().st_size:,} bytes")
                print(f"  SHA-256: {record['sha256']}")
                continue

            if args.dry_run:
                totals["dry_run"] += 1
                print("  Status: would download")
                print(f"  URL: {url}")

                append_log(
                    make_record(
                        accession, filename, url, "dry_run",
                        message="File is listed remotely; no download attempted.",
                    )
                )
                continue

            try:
                destination.parent.mkdir(parents=True, exist_ok=True)

                size, validation = download_file(url, destination)
                checksum = sha256_file(destination)

                totals["downloaded"] += 1

                record = make_record(
                    accession, filename, url, "downloaded",
                    destination, validation,
                    "Downloaded and passed integrity validation.",
                )
                append_log(record)

                print("  Status: downloaded and validated")
                print(f"  Size: {size:,} bytes")
                print(f"  SHA-256: {checksum}")
                print(f"  Validation: {validation}")

            except Exception as error:
                totals["failed"] += 1

                append_log(
                    make_record(
                        accession, filename, url, "failed",
                        message=str(error),
                    )
                )

                print(f"  Download/validation failed: {error}")

            time.sleep(PAUSE_SECONDS)

    print(f"\n{'=' * 72}")
    print("SUMMARY")
    print("=" * 72)

    for status, count in totals.items():
        print(f"{status.replace('_', ' ').title():30s} {count}")

    print(f"\nLog updated: {LOG_FILE}")


if __name__ == "__main__":
    main()
