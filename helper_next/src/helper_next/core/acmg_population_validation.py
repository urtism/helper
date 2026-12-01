"""Compare population criteria with versioned public VCEP reference cases.

This compares criterion codes against the acquired data, not overall clinical
classifications. Different source/data releases remain visible in the report.
"""
from collections import Counter

from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules


def compare_references(fixture):
    if fixture.get("schema_version") != 1 or not isinstance(fixture.get("cases"), list):
        raise ValueError("Fixture di validazione non valida")
    results = []
    for case in fixture["cases"]:
        identity, reference = case["identity"], case["reference"]
        profile = rules.select(identity)
        evaluated = population.evaluate(identity, case["packet"], profile, policy_coverage=rules.coverage(identity))
        actual = sorted(row["code"] for row in evaluated["criteria"])
        expected = sorted(reference["met_population_codes"])
        statuses = {row["code"]: row["status"] for row in evaluated["results"]}
        comparison = "CONCORDANT" if actual == expected else (
            "NOT_EVALUABLE" if not actual and any(statuses.get(code) == "NOT_EVALUABLE" for code in expected)
            else "DISCORDANT")
        results.append(dict(name=case["name"], source_url=reference["source_url"],
            classification_id=reference["classification_id"], source_version=reference["classification_version"],
            reference_classification=reference["classification"], reference_release=reference.get("reported_gnomad_release"),
            current_release=evaluated["release"], profile_id=(profile or {}).get("id"),
            expected_population_codes=expected, actual_population_codes=actual, comparison=comparison,
            outcomes=evaluated["results"], evidence_id=evaluated["evidence_id"]))
    return dict(schema_version=1, acquired_on=fixture.get("acquired_on"),
        scope="Population criterion codes only; not a replication of full VCEP clinical classifications or historic strengths",
        counts=dict(Counter(row["comparison"] for row in results)), cases=results)
