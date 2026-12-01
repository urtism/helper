"""Guarded reconstruction when the source Joint FAF95 itself is missing.

Do not overwrite the original gnomAD packet. A calculated interval is distinct
from an official FAF, from observed AF and from the PM2 binomial upper bound.
"""
from helper_next.core import acmg_population_statistics as statistics


VERSION = "helper-faf-reconstruction-1.1"
RELEASES = {"4.1.0", "4.1.1", "2.1.1", "3.1", "3.1.2"}
ELIGIBLE = {"afr", "amr", "eas", "mid", "nfe", "sas"}
EXCLUDED = {"ami", "asj", "fin", "oth", "remaining"}
POLICY_SOURCE = "https://github.com/broadinstitute/gnomad_methods/blob/main/gnomad/resources/grch38/gnomad.py"
POLICY_SHA256 = "56c34ff154bbed053d839b69e559bd741fb68b5876e4313bd4bd69ab01065ba2"


def reconstruct(joint, populations, release, counts):
    """Return ancestry bounds or an explicit non-evaluable reconstruction reason."""
    result = dict(faf_source="RECONSTRUCTED", faf_calculation=dict(
        method="POISSON_FILTERING_AF", version=VERSION, statistics_version=statistics.FAF_VERSION,
        confidence=.95, source=statistics.FAF_SOURCE, population_policy_source=POLICY_SOURCE,
        population_policy_sha256=POLICY_SHA256,
        precision=statistics.FAF_PRECISION, population_selection="HIGHEST_FAF",
        excluded_populations=sorted(EXCLUDED), dataset="joint", release=release))
    def unavailable(reason):
        return {**result, "error": reason}
    if release not in RELEASES:
        return unavailable("Ricostruzione FAF95 non verificata per questa release")
    eligible = ELIGIBLE if release.startswith("4.") else ELIGIBLE - {"mid"}
    excluded = EXCLUDED if release.startswith("4.") else EXCLUDED | {"mid"}
    if not release.startswith("4."):
        result["faf_calculation"].update(population_policy_source="https://github.com/broadinstitute/gnomad_qc/blob/main/gnomad_qc/v2/annotations/generate_frequency_data.py" if release == "2.1.1" else POLICY_SOURCE,
            population_policy_sha256="ab0f2353412bf2ed4b8e64b495e6eaed76a6ced4c6d4313bd4bd69ab01065ba2" if release == "2.1.1" else POLICY_SHA256,
            excluded_populations=sorted(excluded), dataset="non_cancer_source_product")
    if eligible - populations.keys():
        return unavailable("FAF95 mancante: AC/AN richiesti per tutte le popolazioni idonee")
    if populations.keys() - eligible - excluded or {"oth", "remaining"} <= populations.keys():
        return unavailable("FAF95 mancante: popolazioni sconosciute o alias duplicati")
    observed = {}
    for name, row in populations.items():
        values = counts(row)
        if not values:
            if (name in excluded and type(row.get("ac")) is int and row["ac"] == 0
                    and type(row.get("an")) is int and row["an"] == 0 and row.get("af") is None):
                continue  # No calls in an excluded group, not measured absence.
            return unavailable("FAF95 mancante: conteggi non validi nella popolazione " + name)
        ac, an, _ = values
        if ac > joint["ac"] or an > joint["an"]:
            return unavailable("FAF95 mancante: conteggi discordanti da Joint")
        observed[name] = values
    if (sum(row[0] for row in observed.values()) != joint["ac"]
            or sum(row[1] for row in observed.values()) > joint["an"]):
        return unavailable("FAF95 mancante: la tabella delle popolazioni non ricostruisce Joint")
    rows = []
    for name in sorted(eligible):
        ac, an, af = observed[name]
        try:
            lower, upper = statistics.poisson_faf_interval(ac, an)
        except ValueError as exc:
            return unavailable("Ricostruzione FAF95 non valutabile: " + str(exc))
        rows.append(dict(population=name, ac=ac, an=an, observed_af=af, lower=lower, upper=upper))
    result["faf_calculation"].update(populations=rows, lower=max(row["lower"] for row in rows),
        upper=max(row["upper"] for row in rows), singleton_policy="AC_LE_1_ZERO_NOT_ABSENCE")
    return result
