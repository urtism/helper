"""Extract sample FORMAT fields and legacy annotation columns from a VCF."""

import argparse
import csv
import gzip
from pathlib import Path
import re

from annotation_extractor import calculateImpactValue, tag_modifier


ANNOTATION_HEADER = re.compile(r"^##INFO=<ID=(ANN|CSQ),.*?\bAllele\s*\|([^\"]+)")
FORMAT_HEADER = re.compile(r"^##FORMAT=<ID=([^,>]+)(?:,Number=([^,>]+))?")
BASE_QUALITY_TAGS = ("Basequal", "BaseQ", "BQ", "MBQ", "ABQ", "QB")
MAPPING_QUALITY_TAGS = ("MapQ", "MAPQ", "MQ", "MMQ", "MQM")
REPORT_METRICS = ("Basequal", "MapQ")
VCF_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT", "FILTER", "QUAL", "VCF_ID")
METRIC_COLUMNS = ("RD", "AD") + REPORT_METRICS
FEATURE_FIELDS = {"feature", "status", "caller", "description", "source"}
DEFAULT_FEATURES = Path(__file__).resolve().parents[1] / "files" / "annotation_tsv_features.tsv"


def open_input(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8", newline="")


def read_list(path):
    with open_input(path) as handle:
        lines = (entry.strip() for entry in handle)
        return [line for line in lines if line and not line.startswith("#")]


def read_feature_table(path):
    with open_input(path) as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        header = rows.fieldnames or []
        rows.fieldnames = [name.lstrip("\ufeff") for name in header]
        if not FEATURE_FIELDS <= set(rows.fieldnames):
            raise ValueError("features table requires feature, status, caller, description, and source columns")
        seen = set()
        enabled = []
        for row in rows:
            column = (row["feature"] or "").strip()
            status = (row["status"] or "").strip().lower()
            kind, _, key = (row["source"] or "").strip().partition("/")
            if not column or column in seen or status not in ("enabled", "disabled"):
                raise ValueError("invalid or duplicate feature or status at features table line {}".format(rows.line_num))
            if not key or kind not in ("VCF", "FORMAT", "INFO", "ANN", "METRIC"):
                raise ValueError("invalid source for feature {} at line {}".format(column, rows.line_num))
            if (kind == "VCF" and key not in VCF_COLUMNS) or (kind == "METRIC" and key not in METRIC_COLUMNS):
                raise ValueError("unknown source {}/{} for feature {}".format(kind, key, column))
            seen.add(column)
            if status == "enabled":
                enabled.append((column, kind, key))
        if not enabled:
            raise ValueError("the features table enables no columns")
        return enabled


def legacy_columns(path, format_numbers):
    formats = [tag for tag in format_numbers if tag != "RD" and tag not in REPORT_METRICS]
    if "AD" not in formats:
        formats.append("AD")
    formats.insert(formats.index("AD"), "RD")
    formats.extend(REPORT_METRICS)
    return (
        [(tag, "VCF", tag) for tag in VCF_COLUMNS[:6]]
        + [(tag, "METRIC" if tag in METRIC_COLUMNS else "FORMAT", tag) for tag in formats]
        + [("1000G_AF" if tag == "AF" else tag, "ANN", tag) for tag in read_list(path)]
    )


def read_vcf_header(handle, sample_name, discover_formats):
    formats = {}
    schemas = {}
    for line in iter(handle.readline, ""):
        if line.startswith("#CHROM\t"):
            samples = line.rstrip("\r\n").split("\t")[9:]
            if sample_name in samples:
                sample_column = 9 + samples.index(sample_name)
            elif len(samples) == 1:
                sample_column = 9
            else:
                # The samplesheet editor normalizes hyphens in imported VCF filenames.
                matches = [index for index, name in enumerate(samples, 9) if name.replace("-", "_") == sample_name]
                if len(matches) != 1:
                    raise ValueError("sample {!r} does not identify a unique VCF sample column".format(sample_name))
                sample_column = matches[0]
            if not schemas:
                raise ValueError("annotated VCF requires an ANN or CSQ header with its field layout")
            if discover_formats and not formats:
                # Some imported VCFs carry FORMAT values without their declarations.
                records_start = handle.tell()
                for record in handle:
                    fields = record.split("\t", 9)
                    if len(fields) > 9 and not record.startswith("#"):
                        for key in fields[8].split(":"):
                            if key not in ("", "."):
                                formats[key] = None
                handle.seek(records_start)
            return formats, schemas, sample_column
        match = FORMAT_HEADER.match(line)
        if match:
            formats[match[1]] = match[2]
        match = ANNOTATION_HEADER.match(line)
        if match:
            schemas[match[1]] = ["Allele"] + [field.strip(" '") for field in match[2].split("|")]
    raise ValueError("VCF is missing its #CHROM header")


def select_annotation(annotations, header, transcripts, filter_only_case):
    panel_matches = []
    canonical = []
    fields = {name: index for index, name in enumerate(header)}
    for annotation in annotations:
        transcript = annotation[fields["Feature"]] if "Feature" in fields else ""
        if transcript.split(".")[0] in transcripts:
            panel_matches.append(annotation)
        canonical_value = annotation[fields["CANONICAL"]] if "CANONICAL" in fields else ""
        is_canonical = canonical_value == "YES" if filter_only_case else bool(canonical_value)
        if is_canonical:
            canonical.append(annotation)

    if filter_only_case:
        return next(iter(panel_matches or canonical), None)
    if panel_matches:
        return panel_matches[-1]
    if canonical and "IMPACT" in fields:
        return max(canonical, key=lambda values: calculateImpactValue(values[fields["IMPACT"]]))
    return (canonical or annotations)[0]


def first_metric(values, *tags):
    return next((values[tag] for tag in tags if values.get(tag) not in (None, "", ".")), ".")


def report_metrics(sample, info, ad_number):
    reference = first_metric(sample, "RD", "RO")
    alternate = first_metric(sample, "AD")
    if alternate != "." and (ad_number == "R" or (ad_number is None and "," in alternate)):
        ref_depth, _, alt_depths = alternate.partition(",")
        reference = ref_depth if ref_depth not in ("", ".") else reference
        alternate = alt_depths or "."
    if alternate == ".":
        alternate = first_metric(sample, "AO")

    metrics = {"RD": reference, "AD": alternate}
    for column, tags in (("Basequal", BASE_QUALITY_TAGS), ("MapQ", MAPPING_QUALITY_TAGS)):
        value = first_metric(sample, *tags)
        metrics[column] = first_metric(info, *tags) if value == "." else value
    return metrics


def write_report(vcf, sample_name, features_file, out, transcripts_file=None, only_case_filter=False):
    is_catalogue = str(features_file).lower().endswith((".tsv", ".tsv.gz"))
    transcripts = read_list(transcripts_file) if transcripts_file else []
    filter_only_case = only_case_filter and bool(transcripts_file)
    if not filter_only_case:
        transcripts = [transcript.split(".")[0] for transcript in transcripts]
    transcripts = set(transcripts)

    with open_input(vcf) as annotated, open(out, "w", encoding="utf-8", newline="") as report:
        format_numbers, schemas, sample_column = read_vcf_header(annotated, sample_name, discover_formats=not is_catalogue)
        if is_catalogue:
            columns = read_feature_table(features_file)
        else:
            columns = legacy_columns(features_file, format_numbers)
        report.write("\t".join(name for name, _, _ in columns) + "\n")
        for line in annotated:
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            if len(row) <= sample_column:
                raise ValueError("VCF record has no FORMAT values for sample {!r}".format(sample_name))
            chrom, pos, variant_id, ref, alt, quality, site_filter, info, format_keys = row[:9]
            format_values = dict(zip(format_keys.split(":"), row[sample_column].split(":")))
            info_values = {}
            for item in info.split(";"):
                key, separator, value = item.partition("=")
                if key not in ("", "."):
                    info_values[key] = value if separator else "1"
            sources = {
                "VCF": dict(zip(VCF_COLUMNS, (chrom, pos, sample_name, ref, alt, site_filter, quality, variant_id))),
                "FORMAT": format_values,
                "INFO": info_values,
                "METRIC": report_metrics(format_values, info_values, format_numbers.get("AD")),
            }
            for key, value in info_values.items():
                if key in schemas and value not in ("", "."):
                    schema = schemas[key]
                    records = [record.split("|") for record in value.split(",") if record]
                    if not records:
                        continue
                    for record in records:
                        record.extend([""] * (len(schema) - len(record)))
                    selected = select_annotation(records, schema, transcripts, filter_only_case)
                    if selected is not None:
                        sources["ANN"] = dict(zip(schema, selected))
                        values = []
                        for _, kind, tag in columns:
                            value = sources[kind].get(tag)
                            if kind == "ANN" and value is None:
                                value = tag_modifier(selected, tag, schema)
                            values.append(value or ".")
                        report.write("\t".join(values) + "\n")
                    break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--sample-name", required=True)
    parser.add_argument("--features-file", "--tags-file", dest="features_file", default=DEFAULT_FEATURES)
    parser.add_argument("--out", required=True)
    parser.add_argument("--transcripts-file")
    parser.add_argument("--only-case-filter", action="store_true")
    args = parser.parse_args()
    try:
        write_report(args.vcf, args.sample_name, args.features_file, args.out, args.transcripts_file, args.only_case_filter)
    except (OSError, ValueError) as exc:
        parser.exit(1, "Post-annotation report: {}\n".format(exc))
