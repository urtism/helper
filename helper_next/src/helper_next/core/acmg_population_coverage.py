"""Qualify cached gnomAD site coverage for ACMG without fetching or summing.

The v4 browser supplies v4 exome and v3 genome coverage. Require both
components for Joint; their minimum is a conservative component check, never
a measured Joint mean, gene depth, sex-specific depth or callable-site AN.
"""
import copy
import math

METHOD = "ALL_COMPONENTS"
PM2_MIN_DEPTH = 10
PM2_OPTIMAL_DEPTH = 20
SOURCE = "https://github.com/broadinstitute/gnomad-browser/blob/main/graphql-api/src/queries/coverage-queries.ts"
COMPONENTS = {
    "exomes": ("gnomad_v4_exome_coverage", "4.0"),
    "genomes": ("gnomad_v3_genome_coverage", "3.0.1"),
}


def pm2_default(rule):
    return not {"minimum_coverage", "minimum_exome_coverage", "paired_absence_sources"}.intersection(rule)


def pm2_site_advisory(source):
    """Return the valid site measurements that can use PM2's coverage exception."""
    from helper_next.core.acmg_population_rules import number
    ac = source.get("ac")
    if type(ac) is not int or ac < 0:
        return []
    if ac == 0 and (source.get("absence_evaluable") is not True or not source.get("absence_source")):
        return []
    coverage = source.get("coverage") or {}
    if (coverage.get("available") is not True or coverage.get("adequate") is not False
            or coverage.get("scope") not in (None, "site")):
        return []
    if coverage.get("method") == METHOD:
        components = coverage.get("components")
        if (coverage.get("scope") != "site" or not isinstance(components, dict)
                or set(components) != set(COMPONENTS)
                or not all(isinstance(row, dict) and row.get("scope") == "site" and row.get("available") is True
                           for row in components.values())):
            return []
        parts = [(name, row) for name, row in components.items() if row.get("adequate") is not True]
    else:
        parts = [(None, coverage)]
    for _, row in parts:
        mean, fraction = row.get("mean"), row.get("over_20")
        reference = row.get("minimum_over_20", .8)
        if not (row.get("minimum_mean") in (None, PM2_OPTIMAL_DEPTH)
                and number(mean) and mean >= PM2_MIN_DEPTH and number(fraction) and 0 <= fraction <= 1
                and number(reference) and 0 <= reference <= 1
                and (mean < PM2_OPTIMAL_DEPTH or fraction < reference)):
            return []
    return parts


def qualify(data):
    """Return an ACMG-only view of a verified adapter payload; keep cache intact."""
    from helper_variants import gnomad_frequency

    if (data.get("parser_version") != gnomad_frequency.PARSER_VERSION
            or data.get("dataset") != "gnomad_r4" or data.get("release") not in {"4.1.0", "4.1.1"}
            or data.get("reference_build") != "GRCh38"
            or len(data.get("reference") or "") != 1 or len(data.get("alternate") or "") != 1):
        return data
    datasets = data.get("datasets") or {}
    if not isinstance(datasets, dict):
        return data
    datasets = dict(datasets)
    for name, (index, release) in COMPONENTS.items():
        row = datasets.get(name)
        if not isinstance(row, dict):
            continue
        original = row.get("coverage")
        if not isinstance(original, dict) or original.get("scope"):
            continue
        coverage = dict(original)
        mean, fraction = coverage.get("mean"), coverage.get("over_20")
        if (type(mean) not in {int, float} or not math.isfinite(mean) or mean < 0
                or type(fraction) not in {int, float} or not math.isfinite(fraction) or not 0 <= fraction <= 1):
            coverage["adequate"] = False
        coverage.update(scope="site", dataset=name, coverage_index=index, coverage_release=release,
                        frequency_release=data["release"], source=SOURCE,
                        reference_build="GRCh38", chromosome=data.get("chromosome"), position=data.get("position"))
        datasets[name] = {**row, "coverage": coverage}
    joint = datasets.get("joint")
    existing = (joint.get("coverage") or {}) if isinstance(joint, dict) else {}
    if isinstance(joint, dict) and not existing.get("available") and existing.get("mean") is None and not existing.get("scope"):
        components = {name: copy.deepcopy((datasets.get(name) or {}).get("coverage") or {}) for name in COMPONENTS}
        # A missing product is not evidence that this cohort contributes no AN.
        complete = all(c.get("available") is True and c.get("scope") == "site" for c in components.values())
        if complete:
            fact = dict(available=True, adequate=all(c.get("adequate") is True for c in components.values()),
                scope="site", method=METHOD, mean=None, components=components, source=SOURCE,
                reference_build="GRCh38", chromosome=data.get("chromosome"), position=data.get("position"),
                frequency_release=data["release"])
            datasets["joint"] = {**joint, "coverage": fact}
    return {**data, "datasets": datasets}
