"""Read-only chart facts from evaluated evidence; no fetching or saved criteria."""
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_evaluability as evaluability
from helper_next.core.acmg_population_evaluability import LABELS, _quality


FREQUENCIES = {"AF", "AF_GLOBAL", "AF_POPMAX", "AF_UPPER95", "AF_LOWER_CI", "FAF95"}
ANCESTRIES = {"afr", "amr", "eas", "mid", "nfe", "sas", "asj", "fin", "ami", "remaining", "oth"}
POPULATION_NAMES = {
    "total": "Totale del dataset", "afr": "African / African American", "amr": "Admixed American",
    "eas": "East Asian", "mid": "Middle Eastern", "nfe": "Non-Finnish European", "sas": "South Asian",
    "asj": "Ashkenazi Jewish", "fin": "Finnish", "ami": "Amish", "remaining": "Remaining individuals", "oth": "Other",
}
def _thresholds(profile, results):
    items = []
    for code, rule in (profile or {}).get("criteria", {}).items():
        candidates = [rule] + [{**rule, **route} for route in rule.get("alternatives", [])]
        outcome = next((row for row in results if row["code"] == code), {})
        if outcome.get("route") != "COVERED_ABSENCE" and population.rules.number(outcome.get("threshold")) and outcome.get("operator"):
            # Show the branch actually used in the criterion panel, including
            # conditional count routes and source-specified metric fallbacks.
            matched = next((candidate for candidate in candidates if (
                candidate["threshold"], candidate["operator"], candidate["metric"], candidate.get("strength")) == (
                outcome["threshold"], outcome["operator"], outcome["metric"], outcome.get("strength"))), rule)
            candidates = [{**matched, **{key: outcome[key] for key in ("threshold", "operator", "metric", "strength")
                                       if outcome.get(key) is not None}}]
        for candidate in candidates:
            item = dict(code=code, metric=candidate["metric"], operator=candidate["operator"],
                        value=candidate["threshold"], strength=candidate.get("strength"),
                        plottable=candidate["metric"] in FREQUENCIES,
                        dataset_by_release=candidate.get("dataset_by_release", {}),
                        maximum_value=candidate.get("maximum_threshold"), maximum_operator=candidate.get("maximum_operator"),
                        count_conditions="; ".join(text + str(candidate[key]) for key, text in (
                            ("minimum_joint_ac", "AC ≥"), ("maximum_ac", "AC ≤"),
                            ("maximum_population_ac", "AC massimo per popolazione: ")) if key in candidate))
            if item not in items:
                items.append(item)
    return items


def _groups(row):
    groups = row.get("populations")
    return [group for group in groups if isinstance(group, dict)] if isinstance(groups, list) else []


def _point(row):
    af = row.get("af")
    return dict(af=af if population.rules.number(af) and 0 <= af <= 1 else None,
                ac=row.get("ac"), an=row.get("an"))


def build(evaluation):
    """Compact all cohorts and disjoint ancestry rows, without pooling counts."""
    evidence = evaluation.get("evidence") or {}
    profile = evaluation.get("profile") or {}
    checks = evaluation.get("evaluability") or evaluability.build(evaluation)
    names = evaluability.dataset_names(evaluation)
    datasets = []
    for name in names:
        row = evidence.get(name) or {}
        datasets.append(dict(id=name, label=LABELS[name], release=row.get("release") or evaluation.get("release"),
            presence=row.get("presence"),
            quality={code: checks[code]["datasets"][name] for code in population.rules.CODES}))
    reported_groups = {group.get("id") for row in evidence.values() for group in _groups(row)
                       if group.get("id") in ANCESTRIES}
    # Fixed display slots survive absent records and incomplete ancestry tables.
    # These placeholders do not add population observations to the evidence.
    groups = [group for group in POPULATION_NAMES if group != "total"]
    populations = [dict(id="total", label="TOT", full_label=POPULATION_NAMES["total"],
                        values={name: _point(evidence.get(name) or {}) for name in names})]
    for group_id in groups:
        values = {}
        for name in names:
            source = evidence.get(name) or {}
            group = next((g for g in _groups(source) if g.get("id") == group_id), {})
            point = _point(group)
            if not group and group_id in reported_groups:
                problem = "Popolazione " + group_id.upper() + " non disponibile in questo dataset"
            elif not group:
                problem = None
            elif not population._counts(group):
                problem = "AC/AN/AF della popolazione " + group_id.upper() + " mancanti, non validi o discordanti"
            elif population._counts(source) and (group["ac"] > source["ac"] or group["an"] > source["an"]):
                problem = "Conteggi della popolazione non coerenti con il totale del dataset"
            else:
                problem = None
            if problem:
                point["quality"] = {code: _quality("BLOCKED", problem) for code in population.rules.CODES}
            values[name] = point
        populations.append(dict(id=group_id, label="REM" if group_id == "remaining" else group_id.upper(),
                                full_label=POPULATION_NAMES[group_id], values=values))
    return dict(datasets=datasets, populations=populations, thresholds=_thresholds(profile, evaluation.get("results", [])),
                profile_label=profile.get("label") or profile.get("id"), policy_type=profile.get("policy_type"))
