"""Quality information from the archived per-sample Postprocessing reports."""
import csv
import math
from functools import lru_cache
from pathlib import Path


SITE_METRICS = (
    "QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum", "BaseQRankSum",
    "AC", "AN", "DP", "ExcessHet", "TLOD", "NLOD", "BQ", "MBQ", "MMQ",
)
REPORT_FIELDS = {
    "QC_Status": "status",
    "FILTER": "site_filter",
    "FT": "sample_filter",
    "QC_REVIEW": "review",
    "MissingSiteMetrics": "missing_site_metrics",
    "MissingSampleMetrics": "missing_sample_metrics",
    "AlleleBalance": "allele_balance",
}


def fraction_number(value):
    try:
        fraction = float(value)
    except (TypeError, ValueError):
        return None
    return fraction if 0 <= fraction <= 1 else None


def read_allele_fraction(reference_depth, alternate_depth, metadata):
    """Use the selected alternate's reads over all allelic reads in FORMAT/AD."""
    metadata = metadata if isinstance(metadata, dict) else {}
    fields = metadata.get("format") or {}
    if not isinstance(fields, dict):
        fields = {}
    try:
        allele_number = int(metadata.get("allele_number", 1))
    except (TypeError, ValueError):
        return None
    if allele_number < 1:
        return None

    depths = [_read_count(value) for value in str(fields.get("AD") or "").split(",")]
    if len(depths) > allele_number and all(depth is not None for depth in depths):
        total = sum(depths)
        return depths[allele_number] / total if total > 0 else None
    if allele_number != 1 or len(depths) > 2:
        return None
    reference = next((depth for value in (reference_depth, fields.get("RD"), fields.get("RO"))
                      if (depth := _read_count(value)) is not None), None)
    alternate = next((depth for value in (alternate_depth, fields.get("AO"))
                      if (depth := _read_count(value)) is not None), None)
    if reference is not None and alternate is not None and reference + alternate > 0:
        return alternate / (reference + alternate)
    return None


def _read_count(value):
    try:
        count = float(value)
    except (TypeError, ValueError):
        return None
    return count if math.isfinite(count) and count >= 0 else None


def report_path(run_dir, sample_name):
    if not run_dir or not sample_name or Path(sample_name).name != sample_name:
        return None
    directory = Path(run_dir) / "results" / "POSTPROCESSING" / "quality"
    return directory / (sample_name + ".quality.tsv")


def _allele_key(chromosome, position, reference, alternate):
    chromosome = str(chromosome).upper()
    if chromosome.startswith("CHR"):
        chromosome = chromosome[3:]
    return chromosome, str(position), str(reference).upper(), str(alternate).upper()


def _report_rows(path, sample_name):
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("ID") != sample_name:
                continue
            for alt in (row.get("ALT") or "").split(","):
                key = _allele_key(row.get("CHROM"), row.get("POS"), row.get("REF"), alt)
                yield key, row


def _evidence(row):
    evidence = {target: row[source] for source, target in REPORT_FIELDS.items() if row.get(source)}
    evidence["site_metrics"] = {
        tag: row[tag] or "." for tag in SITE_METRICS if tag in row
    }
    return evidence


@lru_cache(maxsize=4)
def _cached_report(path, sample_name, revision):
    alleles = {}
    for key, row in _report_rows(path, sample_name):
        alleles[key] = None if key in alleles else _evidence(row)
    return alleles


def _detail_keys(detail):
    original = detail.get("metadata", {}).get("original_vcf") or {}
    return tuple(dict.fromkeys(
        _allele_key(allele.get("chromosome"), allele.get("position"), allele.get("reference"), allele.get("alternate"))
        for allele in (detail, original) if allele.get("position") is not None
    ))


def variant_evidences(run_dir, sample_name, details):
    """Look up one batch of alleles while reading a quality report at most once."""
    path = report_path(run_dir, sample_name)
    if path is None:
        return [None] * len(details)
    try:
        stat = path.stat()
        rows = [_detail_keys(detail) for detail in details]
        if stat.st_size <= 1024 * 1024:
            results = _cached_report(path, sample_name, (stat.st_ino, stat.st_mtime_ns, stat.st_size))
        else:
            requested = {key for keys in rows for key in keys}
            results = {}
            for key, row in _report_rows(path, sample_name):
                if key in requested:
                    results[key] = None if key in results else _evidence(row)
    except (OSError, UnicodeError, csv.Error):
        return [None] * len(details)
    return [next((results[key] for key in keys if results.get(key) is not None), None) for keys in rows]


def variant_evidence(run_dir, sample_name, detail):
    return variant_evidences(run_dir, sample_name, [detail])[0]
