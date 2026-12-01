"""Flag technical quality issues in germline GATK VCF records and genotypes."""

import argparse
from collections import Counter
import gzip
import math
import re


SITE_RULES = {
    "SNV": (
        ("QD", "QC_LOW_QD", "<", 2),
        ("FS", "QC_HIGH_FS", ">", 60),
        ("SOR", "QC_HIGH_SOR", ">", 3),
        ("MQ", "QC_LOW_MQ", "<", 40),
        ("MQRankSum", "QC_LOW_MQ_RANK_SUM", "<", -12.5),
        ("ReadPosRankSum", "QC_READ_END_BIAS", "<", -8),
    ),
    "INDEL": (
        ("QD", "QC_LOW_QD", "<", 2),
        ("FS", "QC_HIGH_FS", ">", 200),
        ("ReadPosRankSum", "QC_READ_END_BIAS", "<", -20),
    ),
}
SITE_LABELS = {
    "QC_LOW_QD": "Quality by depth below threshold",
    "QC_HIGH_FS": "Fisher strand bias above threshold",
    "QC_HIGH_SOR": "Strand odds ratio above threshold",
    "QC_LOW_MQ": "RMS mapping quality below threshold",
    "QC_LOW_MQ_RANK_SUM": "Alternate read mapping qualities lower than reference",
    "QC_READ_END_BIAS": "Alternate allele biased toward read ends",
    "QC_LOW_BASEQ_RANK_SUM": "Alternate base qualities lower than reference",
}
SAMPLE_LABELS = {
    "QC_LOW_DP": "Sample depth below 20",
    "QC_LOW_ALT_DEPTH": "Called alternate allele supported by fewer than five reads",
    "QC_LOW_GQ": "Sample genotype quality below 20",
    "QC_LOW_AF": "Autosomal biallelic heterozygote ALT fraction below 0.25",
    "QC_ALLELE_BALANCE_OUTLIER": "Autosomal biallelic heterozygote ALT fraction above 0.75",
}
AUTOSOMES = {str(chrom) for chrom in range(1, 23)}
BASES = set("ACGTN")
METADATA = re.compile(r"^##(FILTER|FORMAT)=<ID=([^,>]+)")
GATK_GERMLINE = re.compile(r"^##(?:GATKCommandLine=<ID=|source=)(?:HaplotypeCaller|GenotypeGVCFs)(?:[\s,>]|$)")
BOUNDS = re.compile(r"^##FORMAT=<ID=AD,Number=([^,>]+)")


def vcf_type(ref, alt):
    if not ref or not alt or set((ref + alt).upper()) - BASES:
        return "OTHER"
    if len(ref) == len(alt) == 1:
        return "SNV"
    return "INDEL" if len(ref) != len(alt) else "OTHER"


def number(value):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def site_quality(info, kind, baseq_min):
    flags, missing = [], []
    rules = SITE_RULES.get(kind, ())
    if rules:
        rules += (("BaseQRankSum", "QC_LOW_BASEQ_RANK_SUM", "<", baseq_min),)
    for metric, label, comparison, cutoff in rules:
        value = number(info.get(metric))
        if value is None:
            missing.append(metric)
        elif (comparison == "<" and value < cutoff) or (comparison == ">" and value > cutoff):
            flags.append(label)
    return flags, missing, len(rules) > len(missing)


def allele_depths(sample, alt_count, ad_number):
    raw_depths = sample.get("AD", ".").split(",")
    reference = sample.get("RD") or sample.get("RO") or "."
    if reference == ".":
        reference = sample.get("RO") or "."
    if ad_number == "R" or (ad_number is None and len(raw_depths) == alt_count + 1):
        if raw_depths[0] != ".":
            reference = raw_depths[0]
        alt_depths = raw_depths[1:]
    else:
        alt_depths = raw_depths
    if alt_count == 1 and (not alt_depths or alt_depths[0] == "."):
        alt_depths = [sample.get("AO") or "."]
    return reference, alt_depths


def sample_quality(chrom, kind, sample, ref_depth, alt_depths):
    flags, missing, review = [], [], []
    alleles = re.split("[/|]", sample.get("GT", "."))
    if not all(allele.isdigit() for allele in alleles):
        return flags, ["GT"], review, None, False
    called = {int(allele) for allele in alleles} - {0}
    if not called:
        return flags, missing, review, None, False

    assessed = False
    for metric, label, cutoff in (("DP", "QC_LOW_DP", 20), ("GQ", "QC_LOW_GQ", 20)):
        value = number(sample.get(metric))
        if value is None:
            missing.append(metric)
        else:
            assessed = True
            if value < cutoff:
                flags.append(label)

    counts = [number(alt_depths[allele - 1]) if allele <= len(alt_depths) else None for allele in called]
    assessed |= any(value is not None for value in counts)
    if any(value is None for value in counts):
        missing.append("AD")
    if any(value is not None and value < 5 for value in counts):
        flags.append("QC_LOW_ALT_DEPTH")

    fraction = None
    chromosome = chrom[3:] if chrom.lower().startswith("chr") else chrom
    if kind in SITE_RULES and chromosome in AUTOSOMES and sorted(alleles) == ["0", "1"]:
        reference = number(ref_depth)
        alternate = counts[0]
        if reference is not None and alternate is not None and reference + alternate > 0:
            fraction = alternate / (reference + alternate)
            if fraction < 0.25:
                flags.append("QC_LOW_AF")
            elif fraction > 0.75:
                review.append("QC_ALLELE_BALANCE_OUTLIER")
        else:
            missing.append("AlleleBalance")
    return flags, missing, review, fraction, assessed


def combined_filter(original, flags, assessed):
    existing = [] if original in ("", ".", "PASS") else original.split(";")
    return ";".join(dict.fromkeys(existing + flags)) or ("PASS" if assessed else original or ".")


def sample_offset(names, requested):
    if requested in names:
        return names.index(requested)
    if len(names) == 1:
        return 0
    matches = [index for index, name in enumerate(names) if name.replace("-", "_") == requested]
    if len(matches) == 1:
        return matches[0]
    raise ValueError("sample {!r} does not identify a unique VCF sample column".format(requested))


def add_header(out, declared):
    for tag, description in {**SITE_LABELS, **SAMPLE_LABELS}.items():
        if ("FILTER", tag) not in declared:
            out.write('##FILTER=<ID={},Description="{}">\n'.format(tag, description))
    for tag, description in (
        ("FT", "Filters applied to the genotype"),
        ("QC_REVIEW", "Variant quality flags for manual review"),
    ):
        if ("FORMAT", tag) not in declared:
            out.write('##FORMAT=<ID={},Number=1,Type=String,Description="{}">\n'.format(tag, description))


def update_sample_fields(row, keys, sample, offset, ft, review):
    if ft == "." and not review:
        return
    added = [tag for tag in ("FT", "QC_REVIEW") if tag not in keys]
    if added:
        # A FORMAT change applies to the whole record, including nonselected samples.
        original_size = len(keys)
        for index in range(9, len(row)):
            fields = row[index].split(":")
            fields.extend(["."] * (original_size + len(added) - len(fields)))
            row[index] = ":".join(fields)
        keys += added
        row[8] = ":".join(keys)
    sample.update(FT=ft, QC_REVIEW=",".join(review) or ".")
    row[offset + 9] = ":".join(sample.get(tag) or "." for tag in keys)


def run(vcf, sample_name, output_vcf, report, baseq_min):
    opener = gzip.open if str(vcf).endswith(".gz") else open
    counts = Counter()
    declared = set()
    germline = False
    ad_number = None
    with opener(vcf, "rt", encoding="utf-8") as source, open(output_vcf, "w", encoding="utf-8") as out, open(
        report, "w", encoding="utf-8"
    ) as audit:
        site_metrics = ("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum", "BaseQRankSum")
        columns = (
            "CHROM", "POS", "ID", "REF", "ALT", "Type", "QC_Status", "FILTER", "FT", "QC_REVIEW",
            "MissingSiteMetrics", "MissingSampleMetrics", "GT", "DP", "RD", "AD", "GQ", "AlleleBalance",
        ) + site_metrics
        audit.write("\t".join(columns) + "\n")
        for line in source:
            if line.startswith("#CHROM\t"):
                samples = line.rstrip("\r\n").split("\t")[9:]
                offset = sample_offset(samples, sample_name) if samples else None
                if germline:
                    add_header(out, declared)
                out.write(line)
                break
            declared.update(METADATA.findall(line))
            germline |= bool(GATK_GERMLINE.match(line))
            match = BOUNDS.match(line)
            if match:
                ad_number = match[1]
            out.write(line)
        else:
            raise ValueError("VCF has no #CHROM header")

        for line in source:
            if not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            chrom, pos, _, ref, alt, _, original, info = row[:8]
            kind = vcf_type(ref, alt)
            site = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
            keys = row[8].split(":") if offset is not None else []
            sample = dict(zip(keys, row[offset + 9].split(":"))) if keys else {}
            ref_depth, alt_depths = allele_depths(sample, len(alt.split(",")), ad_number)
            ft = sample.get("FT", ".")
            site_flags, site_missing, site_assessed = [], [], False
            sample_flags, sample_missing, review = [], [], []
            fraction = None
            if germline:
                site_flags, site_missing, site_assessed = site_quality(site, kind, baseq_min)
                row[6] = combined_filter(original, site_flags, site_assessed)
                if offset is not None:
                    sample_flags, sample_missing, review, fraction, sample_assessed = sample_quality(
                        chrom, kind, sample, ref_depth, alt_depths
                    )
                    ft = combined_filter(ft, sample_flags, sample_assessed)
                    update_sample_fields(row, keys, sample, offset, ft, review)

            if not germline:
                status = "NOT_APPLICABLE"
            elif any(value not in (".", "PASS") for value in (row[6], ft)):
                status = "FLAGGED"
            elif review:
                status = "REVIEW"
            elif site_missing or sample_missing or not site_assessed:
                status = "INCOMPLETE"
            else:
                status = "PASS"
            counts.update([status, *site_flags, *sample_flags, *review])
            out.write("\t".join(row) + "\n")
            audit.write("\t".join([
                chrom, pos, sample_name, ref, alt, kind, status, row[6], ft, ",".join(review) or ".",
                ",".join(site_missing) or ".", ",".join(sample_missing) or ".",
                sample.get("GT") or ".", sample.get("DP") or ".", ref_depth,
                ",".join(alt_depths) or ".", sample.get("GQ") or ".",
                "." if fraction is None else format(fraction, ".4f"),
                *(site.get(tag) or "." for tag in site_metrics),
            ]) + "\n")
    print("profile={}".format("gatk_germline" if germline else "not_applicable"))
    for name, count in sorted(counts.items()):
        print("{}={}".format(name, count))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--sample-name", required=True)
    parser.add_argument("--out-vcf", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--baseq-rank-sum-min", type=float, default=-3.0)
    args = parser.parse_args()
    if not math.isfinite(args.baseq_rank_sum_min):
        parser.error("--baseq-rank-sum-min must be finite")
    try:
        run(args.vcf, args.sample_name, args.out_vcf, args.report, args.baseq_rank_sum_min)
    except (IndexError, OSError, ValueError) as exc:
        parser.exit(1, "Variant quality filtering: {}\n".format(exc))
