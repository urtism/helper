"""Explicit local PM2 policy: highest measured dataset total, ancestry warnings."""
import copy

from helper_next.core import acmg_population as population
from helper_next.core.acmg_population_coverage import pm2_site_advisory


METHOD = "HIGHEST_DATASET_TOTAL_AF"
WARNING_PREFIX = "SOTTOPOPOLAZIONE SOPRA SOGLIA PM2: "
ANCESTRIES = {"afr", "amr", "eas", "mid", "nfe", "sas", "asj", "fin", "ami", "remaining", "oth"}


def exceedances(rule, sources):
    result = []
    for name, source in sources.items():
        total = population._counts(source)
        if not total:
            continue
        groups = source.get("populations")
        for group in groups if isinstance(groups, list) else []:
            if not isinstance(group, dict) or group.get("id") not in ANCESTRIES:
                continue
            counts = population._counts(group)
            if not counts or counts[0] > total[0] or counts[1] > total[1]:
                continue
            if not population.COMPARISONS[rule["operator"]](counts[2], rule["threshold"]):
                result.append(dict(dataset=name, population=group["id"], ac=counts[0], an=counts[1], af=counts[2],
                                   threshold=rule["threshold"], operator=rule["operator"]))
    return result


def warning(fact):
    return (WARNING_PREFIX + fact["dataset"].upper() + " · " + fact["population"].upper()
            + f" — AF {fact['af']:.8g}, AC/AN {fact['ac']}/{fact['an']}; richiesta AF "
            + fact["operator"] + f" {fact['threshold']:.8g}. Avviso non bloccante: "
            "la regola locale PM2 confronta la massima AF totale dei dataset.")


def evaluate(rule, joint, datasets, profile, release, dataset, *, numerical_only=False):
    sources = {name: row for name, row in datasets.items() if name in {"exomes", "genomes", "joint"} and isinstance(row, dict)}
    sources[dataset] = joint
    # Reuse the same per-source technical and coverage gates, without recursively
    # selecting datasets. No AC/AN is added or inferred across sources.
    base = {key: value for key, value in rule.items() if key != "population_selection"}
    adjusted, advisories = population._pm2_coverage_view(sources, base)
    needs_groups = bool(base.get("populations") or base.get("check_all_populations")) or any(
        key in base for key in ("maximum_population_ac", "maximum_homozygotes",
                                "maximum_hemizygotes", "maximum_homo_hemizygotes"))
    candidates = []
    warnings = list(advisories.values())
    for name in ("exomes", "genomes", "joint"):
        if name not in sources:
            continue
        source = adjusted[name]
        groups = source.get("populations")
        if groups and not needs_groups:
            ids = [group.get("id") for group in groups if isinstance(group, dict)] if isinstance(groups, list) else []
            if (not isinstance(groups, list) or len(ids) != len(groups)
                    or any(not isinstance(group, str) for group in ids) or len(set(ids)) != len(ids)):
                warnings.append("POPOLAZIONI gnomAD: " + name.upper()
                                + " · tabella non valida o duplicata, usato il totale")
                source = {**source, "populations": []}
        row = population._evaluate_rule("PM2", base, source, {}, profile, release, dataset=name,
                                        numerical_only=numerical_only)
        # Joint cannot substitute for a component excluded by an independent
        # technical/coverage gate. Recognized FILTER warnings do not exclude it.
        if name == "joint":
            problems = [(key, population._dataset_problem(source, key.upper(), allow_regional=True,
                                                         check_coverage=not numerical_only))
                        for key, source in adjusted.items() if key != "joint" and source.get("presence") == "PRESENT"]
            problems = [(key, problem) for key, problem in problems if problem]
            if problems:
                row.update(status="NOT_EVALUABLE", evaluation_stage="dataset", reason="JOINT FREQ NON UTILIZZABILE: " + "; ".join(
                    key.upper() + " NON VALUTABILI — " + problem for key, problem in problems))
        candidates.append(row)
    total = population._counts(joint)
    if total and any((counts := population._counts(source)) and (counts[0] > total[0] or counts[1] > total[1])
                     for name, source in sources.items() if name != "joint" and dataset == "joint"):
        for row in candidates:
            row.update(status="NOT_EVALUABLE", evaluation_stage="dataset", reason="Conteggi Joint discordanti dai conteggi del dataset separato")
    valid = [row for row in candidates if row["status"] in {"MET", "NOT_MET"} and population.rules.number(row.get("value"))]
    selection = dict(method=METHOD, metric="AF_GLOBAL", selected_dataset=None,
                     candidates=[{key: row.get(key) for key in (
                         "dataset", "status", "value", "ac", "an", "reason", "evaluation_stage")} for row in candidates])
    facts = exceedances(rule, sources)
    warnings.extend(warning(fact) for fact in facts)
    if valid:
        chosen = copy.deepcopy(max(valid, key=lambda row: row["value"]))
        selection["selected_dataset"] = chosen["dataset"]
        chosen["population"] = "total"
        chosen["reason"] = ("Regola locale HELPER: massima AF totale tra i dataset valutabili, "
                            + chosen["dataset"] + f" AF={chosen['value']:.8g}, AC/AN {chosen['ac']}/{chosen['an']}; "
                            + "soglia PM2 " + rule["operator"] + f" {rule['threshold']:.8g} "
                            + ("soddisfatta" if chosen["status"] == "MET" else "non soddisfatta"))
        for row in candidates:
            if row["status"] == "NOT_EVALUABLE" and sources[row["dataset"]].get("presence") == "PRESENT":
                warnings.append("SELEZIONE AF TOTALE PM2: " + row["dataset"].upper() + " escluso — " + row["reason"])
    else:
        chosen = copy.deepcopy(candidates[-1])
        if any(row.get("evaluation_stage") == "evidence" for row in candidates):
            chosen["evaluation_stage"] = "evidence"
        if joint.get("presence") != "NOT_OBSERVED":
            chosen["reason"] = "Massima AF totale PM2 non valutabile: " + "; ".join(
                row["dataset"].upper() + ": " + row["reason"] for row in candidates)
    chosen.update(frequency_selection=selection, warnings=warnings)
    chosen["calculation"] = dict(method=METHOD, denominator_inferred=False, population_exceedances=facts,
                                  selected_dataset=selection["selected_dataset"])
    if advisories:
        chosen["coverage_advisories"] = advisories
        fractions = [name for name in advisories if any(row["over_20"] < row.get("minimum_over_20", .8)
                     for _, row in pm2_site_advisory(sources[name]))]
        if fractions:
            chosen["calculation"]["coverage_fraction_advisory_datasets"] = sorted(fractions)
    return chosen
