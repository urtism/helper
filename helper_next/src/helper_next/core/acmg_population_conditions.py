"""Shared source-specific population comparisons; no source/clinical guesses."""
import operator
import math
import copy

from helper_next.core import acmg_population_statistics as statistics
from helper_next.core.acmg_population_coverage import METHOD as COMPONENT_COVERAGE


COMPARISONS = {">": operator.gt, ">=": operator.ge, "<": operator.lt, "<=": operator.le}


def sex_stratum(row, sex, counts):
    """Use explicit gnomAD sex rows, never a guessed sex denominator."""
    groups = row.get("populations")
    if not isinstance(groups, list):
        return None
    indexed = {}
    for group in groups:
        if not isinstance(group, dict) or not isinstance(group.get("id"), str):
            return None
        key = group["id"]
        if key in indexed and indexed[key] != group:
            return None
        indexed[key] = group
    female, male = indexed.get("XX"), indexed.get("XY")
    f, m, total = (counts(value) if value else None for value in (female, male, row))
    if not f or not m or not total or f[0] + m[0] != total[0] or f[1] + m[1] != total[1]:
        return None
    selected = female if sex == "XX" else male
    result = {**copy.deepcopy(row), **{k: selected.get(k) for k in ("ac", "an", "af", "ac_hom", "ac_hemi")},
              "grpmax_faf95": None, "grpmax_faf95_population": None, "populations": []}
    suffix = "_" + sex
    for key, group in indexed.items():
        if key.endswith(suffix):
            ancestry = key[:-len(suffix)]
            value = counts(group)
            overall = counts(indexed[ancestry]) if ancestry in indexed else None
            if not value or value[0] > result["ac"] or value[1] > result["an"] or not overall or value[0] > overall[0] or value[1] > overall[1]:
                return None
            result["populations"].append({**group, "id": ancestry})
    # An observed site with measured sex AN documents that stratum's count;
    # coverage adequacy remains an independent mandatory absence gate.
    if result["ac"] == 0 and total[0] > 0:
        result.update(absence_evaluable=True, absence_source="gnomAD sex-stratified AC/AN at an observed variant site")
    return result


def partial_sex_comparison(rule, row, counts):
    """Return whether valid partial sex counts exclude rarity, or None if inconsistent."""
    sex = rule["sex"]
    groups = row.get("populations") or []
    total = counts(row)
    if not isinstance(groups, list) or not total:
        return None
    indexed = {}
    for group in groups:
        if not isinstance(group, dict) or not isinstance(group.get("id"), str):
            return None
        key = group["id"]
        if key in indexed and indexed[key] != group:
            return None
        indexed[key] = group
    known = {}
    for key, group in indexed.items():
        ancestry, _, suffix = key.rpartition("_")
        if key not in {"XX", "XY"} and suffix not in {"XX", "XY"}:
            continue
        value = counts(group)
        parent = counts(indexed.get(ancestry, {})) if ancestry else total
        if not value or not parent or value[0] > parent[0] or value[1] > parent[1]:
            return None
        known[key] = value
    if "XX" in known and "XY" in known and any(
            known["XX"][i] + known["XY"][i] != total[i] for i in (0, 1)):
        return None
    for key, value in known.items():
        if key.endswith(("_XX", "_XY")) and key[-2:] in known:
            sex_total = known[key[-2:]]
            if value[0] > sex_total[0] or value[1] > sex_total[1]:
                return None
    if sex == "XX" and any(value[0] > 0 for key, value in known.items() if key == "XY" or key.endswith("_XY")):
        return True
    choices = [known[key] for key in (sex, *(f"{name}_{sex}" for name in rule.get("populations", []))) if key in known]
    metric_index = 0 if rule["metric"] == "AC" else 2
    compare = COMPARISONS[rule["operator"]]
    return any(not compare(value[metric_index], rule["threshold"]) for value in choices
               if value[1] >= rule["minimum_an"])


def compare(rule, row, *, counts, populations):
    """Return source-specific metric facts or None for the standard evaluator."""
    metric = rule["metric"]
    if metric not in {"AC", "GENOTYPES", "AF_GLOBAL", "AF_LOWER_CI", "AF_POPMAX"}:
        return None
    result = dict(value=None, population=None, ac=None, an=None, status="NOT_EVALUABLE", reason="")
    def finish(reason, status="NOT_EVALUABLE"):
        result.update(reason=reason, status=status)
        return result
    if metric in {"AC", "GENOTYPES", "AF_GLOBAL"}:
        ac, an, af = counts(row)
        result.update(ac=ac, an=an, value=ac if metric == "AC" else af)
        if metric == "GENOTYPES":
            values = [row.get(key) for key in rule["count_keys"]]
            if any(type(value) is not int or value < 0 for value in values):
                return finish("Conteggi dei genotipi richiesti non disponibili")
            result["value"] = sum(values)
        if an < rule["minimum_an"]:
            return finish("AN globale insufficiente per la specifica")
        if not COMPARISONS[rule["operator"]](result["value"], rule["threshold"]):
            return finish("Confronto globale non soddisfatto", "NOT_MET")
        conditional = rule.get("population_constraint")
        if conditional:
            for name in conditional["populations"]:
                group = populations.get(name)
                value = counts(group) if group else None
                if not value or value[1] < rule["minimum_an"] or value[0] > ac or value[1] > an:
                    return finish("Conteggi insufficienti nella popolazione richiesta: " + name)
                if value[0] >= conditional["minimum_ac"] and not COMPARISONS[conditional["operator"]](value[2], conditional["threshold"]):
                    return finish("Soglia condizionale non soddisfatta nella popolazione " + name, "NOT_MET")
        return finish("Confronto con conteggi/frequenza globale e condizioni della specifica soddisfatto", "MET")
    candidates = []
    for name in rule["populations"]:
        group = populations.get(name)
        value = counts(group) if group else None
        if not value:
            continue  # One adequate continental group suffices for a benign rule.
        ac, an, _ = value
        if ac > row["ac"] or an > row["an"]:
            return finish("Conteggi di popolazione non coerenti con la fonte")
        if an >= rule["minimum_an"] and ac >= rule.get("minimum_ac", 1):
            lower = statistics.binomial_lower(ac, an, rule["confidence"]) if metric == "AF_LOWER_CI" else ac / an
            candidates.append((lower, name, ac, an))
    if not candidates:
        return finish("Nessuna popolazione con AC/AN sufficienti per il limite inferiore richiesto")
    value, name, ac, an = max(candidates)
    result.update(value=value, population=name, ac=ac, an=an)
    if metric == "AF_LOWER_CI":
        result["calculation"] = dict(method=statistics.METHOD, confidence=rule["confidence"],
            direction="LOWER", source=statistics.SOURCE, confidence_label=rule.get("confidence_label"))
    met = COMPARISONS[rule["operator"]](value, rule["threshold"])
    if "maximum_threshold" in rule:
        met &= COMPARISONS[rule["maximum_operator"]](value, rule["maximum_threshold"])
    return finish("Frequenza/limite inferiore confrontato con la soglia della specifica", "MET" if met else "NOT_MET")


def gates(rule, row, datasets, *, check_coverage=True):
    """Evaluate required direct source facts before a criterion is compared."""
    if rule["metric"] == "GENOTYPES" or "minimum_homozygotes" in rule or "maximum_homo_hemizygotes" in rule:
        hom, hemi = row.get("ac_hom"), row.get("ac_hemi")
        if ((hom is not None and (type(hom) is not int or hom < 0 or 2 * hom > row["ac"]))
                or (hemi is not None and (type(hemi) is not int or hemi < 0 or hemi > row["ac"]))
                or type(hom) is int and type(hemi) is int and 2 * hom + hemi > row["ac"]):
            return "Conteggi dei genotipi non coerenti con AC", "NOT_EVALUABLE"
        observations = list(row.get('populations') or [])
        for name, source in datasets.items():
            if name != 'joint' and source.get('presence') == 'PRESENT':
                observations.append(source)
                observations.extend(source.get('populations') or [])
        for observation in observations:
            if not isinstance(observation, dict):
                return "Conteggi di genotipi delle popolazioni non validi", "NOT_EVALUABLE"
            for key, total in [('ac_hom',hom),('ac_hemi',hemi)]:
                count = observation.get(key)
                if count is not None and (type(count) is not int or count < 0 or type(total) is int and count > total):
                    return "Conteggi dei genotipi discordanti con il totale", "NOT_EVALUABLE"
    for name, minimum in (("minimum_joint_ac", rule.get("minimum_joint_ac")),):
        if minimum is not None and row["ac"] < minimum:
            return "AC globale insufficiente", "NOT_EVALUABLE"
    if "maximum_ac" in rule and row["ac"] > rule["maximum_ac"]:
        return "Superato il conteggio AC massimo della specifica", "NOT_MET"
    if "minimum_homozygotes" in rule:
        count = row.get("ac_hom")
        if type(count) is not int or count < 0:
            return "Conteggio di omozigoti non disponibile", "NOT_EVALUABLE"
        if count < rule["minimum_homozygotes"]:
            return "Omozigoti insufficienti per la via della specifica", "NOT_MET"
    if check_coverage and "minimum_coverage" in rule:
        coverage = row.get("coverage") or {}
        required_scope = rule.get("coverage_scope")
        if required_scope and coverage.get("scope") != required_scope:
            return "Copertura " + required_scope + " richiesta dalla specifica non documentata", "NOT_EVALUABLE"
        components = [coverage]
        if coverage.get("method") == COMPONENT_COVERAGE:
            sources = coverage.get("components") or {}
            if coverage.get("scope") != "site" or not isinstance(sources, dict) or set(sources) != {"exomes", "genomes"}:
                return "Componenti della copertura del sito incomplete", "NOT_EVALUABLE"
            components = list(sources.values())
            if any(not isinstance(c, dict) or c.get("scope") != "site" or c.get("available") is not True
                   or c.get("adequate") is not True for c in components):
                return "Componenti della copertura del sito incomplete", "NOT_EVALUABLE"
        for component in components:
            mean = component.get("mean")
            if (not isinstance(mean, (int, float)) or isinstance(mean, bool) or not math.isfinite(mean)
                    or not COMPARISONS[rule.get("coverage_operator", ">=")](mean, rule["minimum_coverage"])):
                return "Copertura richiesta dalla specifica non documentata", "NOT_EVALUABLE"
    if check_coverage and "minimum_exome_coverage" in rule and "exomes" not in datasets:
        return "Contributo e copertura exome non documentati", "NOT_EVALUABLE"
    if check_coverage and "minimum_exome_coverage" in rule and (datasets.get("exomes") or {}).get("presence") == "PRESENT":
        coverage = (datasets["exomes"].get("coverage") or {}).get("mean")
        if not isinstance(coverage, (int, float)) or isinstance(coverage, bool) or not math.isfinite(coverage) or not coverage >= rule["minimum_exome_coverage"]:
            return "Profondità exome richiesta dalla specifica non documentata", "NOT_EVALUABLE"
    if "maximum_homo_hemizygotes" in rule:
        values = [row.get(key) for key in ("ac_hom", "ac_hemi")]
        if any(type(value) is not int or value < 0 for value in values):
            return "Conteggi homo/hemizygotes richiesti non documentati", "NOT_EVALUABLE"
        if sum(values) > rule["maximum_homo_hemizygotes"]:
            return "Superato il limite combinato homo/hemizygotes", "NOT_MET"
    return None
