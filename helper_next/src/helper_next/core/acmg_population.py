"""Auditable BA1/BS1/PM2 evaluator over the existing gnomAD Joint payload.

No network, ranking scores, prevalence defaults or exome/genome count sums.
The caller verifies allele identity through SourceManager before evaluation.
"""
import copy
import json
import math
import operator

from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_digest import digest
from helper_next.core import acmg_population_statistics as statistics
from helper_next.core import acmg_population_faf as faf
from helper_next.core import acmg_population_conditions as conditions
from helper_next.core import acmg_population_flags as annotation_flags
from helper_next.core import acmg_population_coverage as coverage_policy
from helper_next.core import acmg_population_absence as absence


VERSION = "helper-acmg-population-2.10.3"
DISCREPANCY = "discrepant_frequencies"
DISCREPANCY_WARNING = "Discrepanza di frequenza tra esomi e genomi gnomAD (discrepant_frequencies)"
COVERAGE_WARNING_PREFIX = "COPERTURA gnomAD: "
COMBINED_SEX_POLICY = "LOCAL_COMBINED_SEX"
COMPARISONS = {">": operator.gt, ">=": operator.ge, "<": operator.lt, "<=": operator.le}
GUIDANCE = "https://www.clinicalgenome.org/site/assets/files/9445/june_2025_communication_to_clingen_vceps_from_clingen_vcep_review_committee.pdf"
# One-based, inclusive GRCh38 X coordinates: Ensembl human_PARS.html.
X_PAR = ((10001, 2781479), (155701383, 156030895))


def criterion_note(row):
    """Keep worksheet notes within its limit; full diagnostics stay in evidence."""
    reason = row["reason"]
    if len(reason) <= 1000:
        return reason
    warnings = list(dict.fromkeys(warning.split(" — ", 1)[0] for warning in row.get("warnings", [])))
    summary = reason.split("; avviso: ", 1)[0][:400]
    if warnings:
        summary += "; avviso: " + "; ".join(warnings)
    return summary[:900] + "… Dettagli completi e filtri originali nell'evidenza delle frequenze."


def _counts(row):
    ac, an, af = (row.get(key) for key in ("ac", "an", "af"))
    if type(ac) is not int or type(an) is not int or not 0 <= ac <= an or an <= 0:
        return None
    if not rules.number(af) or not 0 <= af <= 1 or not math.isclose(af, ac / an, rel_tol=1e-6, abs_tol=1e-12):
        return None
    return ac, an, af


def _quality(row, *, allow_regional=False, check_coverage=True):
    return (isinstance(row, dict) and row.get("presence") == "PRESENT" and annotation_flags.filters_usable(row.get("filters"))
            and annotation_flags.usable(row.get("flags", []), allow_regional=allow_regional) and row.get("unreliable") is not True
            and not (check_coverage and (row.get("coverage") or {}).get("available") is True
                     and (row.get("coverage") or {}).get("adequate") is False))


def _coverage_problem(coverage, label, *, fraction_advisory=False, depth_advisory=False):
    """Describe measured coverage against its recorded limits, without defaults."""
    def display(value):
        return f"{value:.2f}".rstrip("0").rstrip(".").replace(".", ",")
    details = []
    fraction, minimum = coverage.get("over_20"), coverage.get("minimum_over_20")
    if rules.number(fraction) and 0 <= fraction <= 1:
        text = display(100 * fraction) + "% dei campioni a ≥20×"
        if rules.number(minimum) and 0 <= minimum <= 1:
            comparison = "riferimento " if fraction_advisory else "richiesto almeno "
            text += " (" + comparison + display(100 * minimum) + "%)"
        details.append(text)
    mean, minimum = coverage.get("mean"), coverage.get("minimum_mean")
    if rules.number(mean) and mean >= 0:
        text = "profondità media " + display(mean) + "×"
        if rules.number(minimum) and minimum >= 0:
            text += " (minimo " + display(minimum) + "×)"
        details.append(text)
    if depth_advisory:
        reason = f"Copertura non ottimale {label} (riferimento {coverage_policy.PM2_OPTIMAL_DEPTH}×)"
    elif fraction_advisory:
        reason = "Copertura " + label + " sotto il riferimento per la quota a ≥20×"
    else:
        reason = "Copertura " + label + " insufficiente secondo i controlli della fonte"
    return reason + (": " + "; ".join(details) if details else "")


def _pm2_coverage_view(sources, rule):
    """Apply the default PM2 floor to a temporary view, keeping raw coverage in evidence."""
    adjusted, advisories = dict(sources), {}
    if not coverage_policy.pm2_default(rule):
        return adjusted, advisories
    for name, source in sources.items():
        if not isinstance(source, dict):
            continue
        coverage = source.get("coverage") or {}
        parts = coverage_policy.pm2_site_advisory(source)
        if parts:
            messages = []
            for component, row in parts:
                label = name.upper() + (" · " + component.upper() if component else "")
                messages.append(_coverage_problem({**row, "minimum_mean": coverage_policy.PM2_MIN_DEPTH}, label,
                    fraction_advisory=True, depth_advisory=row["mean"] < coverage_policy.PM2_OPTIMAL_DEPTH))
            advisories[name] = COVERAGE_WARNING_PREFIX + " · ".join(messages) + ". Avviso non bloccante per PM2."
            adjusted[name] = {**source, "coverage": {**coverage, "adequate": True}}
        elif (coverage.get("available") is True and coverage.get("adequate") is False
              and coverage.get("scope") in (None, "site") and rules.number(coverage.get("mean"))
              and coverage.get("minimum_mean") in (None, coverage_policy.PM2_OPTIMAL_DEPTH)
              and coverage["mean"] < coverage_policy.PM2_MIN_DEPTH):
            adjusted[name] = {**source, "coverage": {**coverage, "minimum_mean": coverage_policy.PM2_MIN_DEPTH}}
    return adjusted, advisories


def _dataset_problem(row, label, *, allow_regional=False, check_coverage=True):
    """Expose the failing source fact without weakening the quality gate."""
    if not isinstance(row, dict) or not row:
        return "Dati " + label + " mancanti"
    if row.get("presence") == "NOT_OBSERVED":
        return ("Variante non osservata nel dataset " + label
                + ": assenza non verificabile dai conteggi AC/AN. La sola copertura regionale non fornisce AN")
    if row.get("presence") != "PRESENT":
        return "Stato di presenza nel dataset " + label + " non disponibile"
    filters = row.get("filters")
    if filters is None:
        return "Filtri di qualità " + label + " non disponibili"
    if not annotation_flags.filters_usable(filters):
        return annotation_flags.filter_problem(annotation_flags.blocking_filters(filters), label) if isinstance(filters, list) else "Filtri di qualità " + label + " non validi"
    blocking_flags = annotation_flags.blocking(row.get("flags", []), allow_regional=allow_regional)
    if blocking_flags:
        return "Flag di qualità " + label + " da verificare: " + ", ".join(map(str, blocking_flags))
    if row.get("unreliable") is True:
        return "Dati " + label + " contrassegnati come inaffidabili"
    coverage = row.get("coverage") or {}
    if check_coverage and coverage.get("available") is True and coverage.get("adequate") is False:
        return _coverage_problem(coverage, label)
    if not _counts(row):
        missing = [name.upper() for name in ("ac", "an", "af") if row.get(name) is None]
        return ("Dati " + label + " incompleti: manca " + ", ".join(missing) if missing
                else "Conteggi AC/AN/AF " + label + " non validi o discordanti")
    if not _quality(row, allow_regional=allow_regional, check_coverage=check_coverage):
        return "Qualità dei dati " + label + " da verificare"


def _scope_identity(identity, data):
    """Resolve only X-linked scope; keep clinical and absence identities intact.

    A GRCh38 payload alone cannot establish the relationship to a GRCh37
    allele. Reuse the adapter's local, exact source/target projection check
    and bind it to this payload's allele, parser, dataset and release.
    """
    mode = identity.get("inheritance", [])
    if (len(mode) != 1 or mode[0] not in rules.MODES or not mode[0].startswith("X_LINKED")
            or identity.get("assembly") != "GRCh37"
            or str(identity.get("chromosome", "")).removeprefix("chr") != "X"):
        return identity, None, None
    import sqlite3
    from helper_variants import gnomad_frequency as gnomad
    fields = ("assembly", "chromosome", "position", "reference", "alternate")
    source = {key: identity.get(key) for key in fields}
    fact = dict(method="CACHED_ALLELIC_PROJECTION", source=source, status="NOT_VERIFIED")
    try:
        key = gnomad.cache_key(*(source[field] for field in fields))
        if not gnomad._matches_context(data, key):
            raise ValueError("Payload does not match the projected allele and release")
        target = dict(zip(fields, gnomad._allele(*(data.get(field) for field in (
            "reference_build", "chromosome", "position", "reference", "alternate")))))
        if target["chromosome"] != "X":
            raise ValueError("Projected allele is not on chromosome X")
    except (TypeError, ValueError, OSError, sqlite3.Error):
        error = ("Profilo X-linked: proiezione allelica GRCh37→GRCh38 non verificabile in cache "
                 "o non corrispondente all'allele e alla release gnomAD; acquisire/verificare i dati gnomAD")
        fact["reason"] = error
        return identity, fact, error
    fact.update(status="VERIFIED", target=target, gnomad_cache_key=key)
    return {**identity, **target}, fact, None


def _scope(identity):
    mode = identity.get("inheritance", [])
    if len(mode) != 1 or mode[0] not in rules.MODES:
        return "Ereditarietà unica e supportata non disponibile"
    chromosome = str(identity.get("chromosome", "")).removeprefix("chr")
    if mode[0].startswith("X_LINKED"):
        if chromosome != "X" or identity.get("assembly") != "GRCh38":
            return "Il profilo X-linked richiede un allele sul cromosoma X in GRCh38"
        start = identity.get("position")
        if type(start) is not int:
            return "Posizione non disponibile"
        end = start + len(identity.get("reference", "")) - 1
        if any(start <= right and end >= left for left, right in X_PAR):
            return "Regione pseudoautosomica: il modello X-linked non è applicabile"
    elif chromosome not in {str(value) for value in range(1, 23)}:
        return "Il profilo autosomico richiede un allele su un autosoma"
    return None


def _upper_confidence(rule, joint, by_id):
    """Reviewed upper-CI route, with explicit ancestry selection and exclusions."""
    result = dict(status="NOT_EVALUABLE", reason="", calculation=dict(
        method=statistics.METHOD, version=statistics.VERSION, confidence=rule["confidence"],
        confidence_label=rule.get("confidence_label"),
        population_selection=rule["population_selection"], source=statistics.SOURCE))
    def finish(reason, status="NOT_EVALUABLE"):
        result.update(reason=reason, status=status)
        return result
    aliases = rule.get("population_aliases", {})
    canonical = {}
    for name, row in by_id.items():
        key = aliases.get(name, name)
        if key in canonical:
            return finish("Popolazioni duplicate dopo la normalizzazione degli identificativi")
        canonical[key] = row
    required = set(rule["populations"]) | set(rule["excluded_populations_require_absence"])
    optional = set(rule.get("optional_absence_populations", []))
    if required - canonical.keys():
        return finish("Conteggi mancanti per le popolazioni richieste: " + ", ".join(sorted(required - canonical.keys())))
    if canonical.keys() - required - optional:
        return finish("Popolazioni non previste dal profilo: revisione richiesta")
    counts = {}
    for name, row in canonical.items():
        value = _counts(row)
        if not value:
            # An optional cohort with no calls is not converted to measured
            # absence. It contributes neither a bound nor an inferred AN.
            if (name in optional and type(row.get("ac")) is int and type(row.get("an")) is int
                    and row["ac"] == 0 and row["an"] == 0 and row.get("af") is None):
                continue
            return finish("AC/AN/AF non valutabili nella popolazione " + str(name))
        if value[0] > joint["ac"] or value[1] > joint["an"]:
            return finish("Conteggi di popolazione discordanti da Joint")
        counts[name] = value
    # An ancestry table must account for every observed allele. An omitted or
    # unrecognized group cannot hide a contradiction to rarity.
    if (sum(value[0] for value in counts.values()) != joint["ac"]
            or sum(value[1] for value in counts.values()) > joint["an"]):
        return finish("La tabella delle popolazioni non ricostruisce i conteggi Joint")
    excluded_observations = {name: counts[name][0] for name in sorted(set(rule["excluded_populations_require_absence"]) | optional)
                             if name in counts and counts[name][0] > 0}
    candidates = [(name, counts[name]) for name in rule["populations"]]
    highest = max(value[2] for name, value in candidates)
    # When observed frequencies tie, keep the most conservative upper bound.
    candidates = [(name, value) for name, value in candidates if value[2] == highest]
    def comparison_value(item):
        _, (ac, an, observed) = item
        return observed if "upper_ci_minimum_ac" in rule and 0 < ac < rule["upper_ci_minimum_ac"] else statistics.binomial_upper(ac, an, rule["confidence"])
    chosen = max(candidates, key=lambda item: (comparison_value(item), item[0]))
    name, (ac, an, af) = chosen
    raw_route = "upper_ci_minimum_ac" in rule and 0 < ac < rule["upper_ci_minimum_ac"]
    upper = af if raw_route else statistics.binomial_upper(ac, an, rule["confidence"])
    result.update(value=upper, population=name, ac=ac, an=an)
    result["calculation"].update(observed_af=af, upper_bound=upper,
        comparison_metric="AF" if raw_route else "AF_UPPER95",
        excluded_populations_checked=sorted(set(rule["excluded_populations_require_absence"])),
        excluded_observations=excluded_observations,
        optional_populations_without_calls=sorted(optional - counts.keys()))
    if an < rule["minimum_an"]:
        return finish("AN insufficiente nella popolazione con la massima frequenza osservata")
    met = COMPARISONS[rule["operator"]](upper, rule["threshold"])
    observed_groups = [group for group, value in counts.items() if value[0] > 0]
    count_route = next((route for route in rule.get("count_routes", [])
                        if observed_groups == [name] and 0 < ac <= route["maximum_ac"] and an >= route["minimum_an"]), None)
    result["calculation"]["count_route"] = dict(status="MET" if count_route else "NOT_MET",
        single_population_only=True, matched=copy.deepcopy(count_route))
    if count_route and not met:
        return finish("La via AC/AN e il limite superiore binomiale sono discordanti: revisione richiesta")
    if met and excluded_observations:
        return finish("Osservazioni nelle popolazioni escluse " + ", ".join(excluded_observations)
                      + ": revisione dell'effetto fondatore richiesta")
    result["calculation"]["activation_route"] = "COUNT_TABLE_AND_UPPER_CI" if count_route else "UPPER_CI"
    return finish(("AF osservata (AC sotto il minimo per CI) " if raw_route else "Limite superiore binomiale " + rule.get("confidence_label", "unilaterale al 95%") + " ") + ("entro" if met else "oltre")
                  + " la soglia del profilo", "MET" if met else "NOT_MET")


def _inadequate_cohorts(datasets):
    return [name for name in ("exomes", "genomes")
            if (datasets.get(name) or {}).get("presence") == "PRESENT"
            and ((datasets[name].get("coverage") or {}).get("available") is True)
            and ((datasets[name].get("coverage") or {}).get("adequate") is False)]


def _measured_coverage(row):
    coverage = row.get("coverage") or {}
    mean, fraction = coverage.get("mean"), coverage.get("over_20")
    return (coverage.get("available") is True and rules.number(mean) and mean >= 0
            and rules.number(fraction) and 0 <= fraction <= 1)


def _cohort_frequency(code, rule, joint, datasets, profile, release, *, coverage_fallback=False, numerical_only=False):
    """Local exception: compare like metrics across independently usable cohorts.

    Never clear source facts, pool counts, replace a FAF with an AF, or relax a
    source-pinned/count/genotype specification. Explicitly inadequate coverage
    may exclude a cohort, but must not hide an observation contradicting rarity.
    """
    joint_checks = {**joint, "filters": [], "coverage": {}}
    coverage_advisory = code in {"BA1", "BS1"} or numerical_only
    if _dataset_problem(joint_checks, "Joint", allow_regional=coverage_advisory):
        return None
    # These bounds explicitly concern combined counts or corroborating sources;
    # substituting a single cohort could silently change the VCEP's semantics.
    combined_requirements = {"minimum_joint_ac", "maximum_ac", "minimum_homozygotes",
        "maximum_homozygotes", "maximum_hemizygotes", "maximum_homo_hemizygotes",
        "minimum_exome_coverage", "requires_sex_specific"}
    if combined_requirements.intersection(rule) or rule["metric"] not in {
            "AF", "FAF95", "AF_UPPER95", "AF_GLOBAL", "AF_POPMAX", "AF_LOWER_CI"}:
        return None
    excluded = _inadequate_cohorts(datasets) if coverage_fallback and not coverage_advisory else []
    outcomes, facts = [], []
    for name in ("exomes", "genomes"):
        source = datasets.get(name) or {}
        if source.get("presence") != "PRESENT":
            facts.append(dict(dataset=name, status="NOT_EVALUABLE", evaluation_stage="dataset",
                              reason="Osservazione separata non disponibile"))
            continue
        counts = _counts(source)
        if counts and (counts[0] > joint["ac"] or counts[1] > joint["an"]):
            return None  # A discrepancy flag does not excuse inconsistent counts.
        outcome = _evaluate_rule(code, rule, source, {}, profile, release, dataset=name, numerical_only=numerical_only)
        coverage = source.get("coverage") or {}
        if coverage_fallback and not coverage_advisory and name not in excluded and not (
                _measured_coverage(source) and coverage.get("adequate") is True):
            outcome.update(status="NOT_EVALUABLE", evaluation_stage="dataset",
                           reason="Copertura adeguata del dataset non documentata")
        if outcome["status"] == "NOT_EVALUABLE" and "copertura" not in outcome["reason"].lower():
            if coverage.get("available") is not True:
                outcome["reason"] += "; copertura non disponibile"
            elif coverage.get("adequate") is False:
                outcome["reason"] += "; " + _coverage_problem(coverage, name)
        outcomes.append(outcome)
        facts.append({**{key: outcome.get(key) for key in (
            "dataset", "status", "metric", "value", "population", "ac", "an", "reason", "evaluation_stage")},
            "observed_af": source.get("af")})
    evaluable = [row for row in outcomes if row["status"] in {"MET", "NOT_MET"} and rules.number(row.get("value"))]
    selection = dict(method="HIGHEST_EVALUABLE_COHORT_METRIC",
                     flag=DISCREPANCY if DISCREPANCY in joint.get("filters", []) else None,
                     trigger=("COVERAGE_WARNING_ONLY" if coverage_advisory else "INSUFFICIENT_COMPONENT_COVERAGE")
                             if coverage_fallback else "DISCREPANT_FREQUENCIES",
                     coverage_excluded=excluded, metric=rule["metric"], candidates=facts, selected_dataset=None)
    # A verified count/genotype condition can already exclude rarity before a
    # frequency is computed. Such NOT_MET outcomes must not be discarded or
    # ranked as if their missing frequency were zero.
    condition_exclusions = [row for row in outcomes if code == "PM2" and row["status"] == "NOT_MET"
                            and not rules.number(row.get("value"))]
    if condition_exclusions:
        selected = copy.deepcopy(condition_exclusions[0])
        selection.update(method="COHORT_RULE_CONDITION_EXCLUDES_PM2", selected_dataset=selected["dataset"])
        selected["frequency_selection"] = selection
        selected["reason"] += "; condizione della specifica non soddisfatta nel dataset " + selected["dataset"]
        return selected
    if any(row["metric"] != rule["metric"] for row in evaluable):
        return None  # Source-specific AF fallbacks cannot be ranked against FAF95.
    failures = ". ".join(row["dataset"].upper() + ": " + row["reason"]
                         for row in facts if row["status"] == "NOT_EVALUABLE")
    if not evaluable:
        return dict(code=code, status="NOT_EVALUABLE", strength=rule["strength"], metric=rule["metric"],
                    value=None, population=None, ac=None, an=None, threshold=rule["threshold"],
                    operator=rule["operator"], minimum_an=rule["minimum_an"], dataset="joint",
                    reason="Non valutabile: nessun dataset supera i controlli richiesti. " + failures,
                    evaluation_stage="evidence" if any(row.get("evaluation_stage") == "evidence" for row in facts) else "dataset",
                    frequency_selection=selection)
    selected = copy.deepcopy(max(evaluable, key=lambda row: row["value"]))
    selection["selected_dataset"] = selected["dataset"]
    selected["frequency_selection"] = selection
    if code == "PM2" and selected["status"] == "MET" and len(evaluable) != len(facts) - len(excluded):
        selected.update(status="NOT_EVALUABLE", evaluation_stage="evidence",
                        reason="Rarità non confermabile in tutti i dataset richiesti. " + failures)
    else:
        selected["reason"] += "; utilizzato il valore " + rule["metric"] + " più alto tra i dataset valutabili (" + selected["dataset"] + ")"
    if code == "PM2" and selected["status"] == "MET":
        for name in excluded:
            # A low-coverage cohort cannot activate a criterion, but its valid
            # observed high frequency must not be hidden by the cohort switch.
            observation = {**datasets[name], "coverage": {}}
            contradiction = _evaluate_rule(code, rule, observation, {}, profile, release, dataset=name)
            if contradiction["status"] == "NOT_MET":
                selected.update(status="NOT_MET", reason="Rarità non confermata: osservazione oltre i limiti del profilo nel dataset " + name + " escluso per copertura")
                selection["contradictory_observation"] = contradiction
                break
    return selected


def _evaluate_rule(code, rule, joint, datasets, profile, release, dataset="joint", *, numerical_only=False):
    if code == "PM2" and rule.get("population_selection") == "HIGHEST_DATASET_TOTAL_AF":
        from helper_next.core.acmg_population_totals import evaluate as evaluate_totals
        return evaluate_totals(rule, joint, datasets, profile, release, dataset, numerical_only=numerical_only)
    if rule.get("paired_absence_sources"):
        return dict(code=code, status="NOT_EVALUABLE", strength=rule["strength"], metric=rule["metric"],
                    value=None, population=None, ac=None, an=None, threshold=rule["threshold"], operator=rule["operator"],
                    minimum_an=rule["minimum_an"], reason="PM2 richiede entrambi i dataset storici e copertura regionale indipendente",
                    dataset="joint", evaluation_stage="source")
    if rule.get("dataset_by_release"):
        name = rule["dataset_by_release"][release]
        selected = {key: value for key, value in rule.items() if key != "dataset_by_release"}
        row = _evaluate_rule(code, selected, datasets.get(name) or {}, {}, profile, release, dataset=name,
                             numerical_only=numerical_only)
        pending = [row]
        while pending:
            outcome = pending.pop()
            outcome["dataset"] = name
            pending.extend(outcome.get("alternative_results", []))
        return row
    if rule.get("alternatives"):
        base = {key: value for key, value in rule.items() if key != "alternatives"}
        rows = [_evaluate_rule(code, candidate, joint, datasets, profile, release, dataset=dataset,
                              numerical_only=numerical_only)
                for candidate in [base] + [{**base, **route} for route in rule["alternatives"]]]
        met = [row for row in rows if row["status"] == "MET"]
        selected = max(met, key=lambda row: {"SUPPORTING": 1, "STRONG": 4, "STAND_ALONE": 8}[row["strength"]]) if met else next((row for row in rows if row["status"] == "NOT_EVALUABLE"), rows[0])
        return {**selected, "alternative_results": rows}
    advisories = {}
    if code == "PM2":
        adjusted, advisories = _pm2_coverage_view({**datasets, dataset: joint}, rule)
        joint = adjusted[dataset]
        datasets = {name: adjusted[name] for name in datasets}
    result = dict(code=code, status="NOT_EVALUABLE", strength=rule["strength"], metric=rule["metric"],
                  value=None, population=None, ac=None, an=None, threshold=rule["threshold"], operator=rule["operator"],
                  minimum_an=rule["minimum_an"], reason="", dataset=dataset)
    if advisories:
        result.update(coverage_advisories=advisories, warnings=list(advisories.values()))
    def finish(reason, status="NOT_EVALUABLE", *, stage="evidence"):
        result.update(status=status, reason=reason)
        if status == "NOT_EVALUABLE":
            result["evaluation_stage"] = stage
        return result
    coverage_advisory = code in {"BA1", "BS1"} or numerical_only
    inadequate = _inadequate_cohorts(datasets)
    coverage_fallback = bool(inadequate) and (coverage_advisory or all(_measured_coverage(datasets[name]) for name in inadequate) and any(
        row.get("presence") == "PRESENT" and _measured_coverage(row)
        and (row.get("coverage") or {}).get("adequate") is True
        for row in (datasets.get(name) or {} for name in ("exomes", "genomes"))))
    joint_blocking_filters = annotation_flags.blocking_filters(joint.get("filters"))
    if dataset == "joint" and joint_blocking_filters in ([], [DISCREPANCY]) and (
            joint_blocking_filters == [DISCREPANCY] or coverage_fallback):
        resolved = _cohort_frequency(code, rule, joint, datasets, profile, release,
                                     coverage_fallback=coverage_fallback, numerical_only=numerical_only)
        if resolved is not None:
            if advisories:
                resolved.update(coverage_advisories=advisories, warnings=list(advisories.values()))
            return resolved
    problem = _dataset_problem(joint, {"joint": "Joint", "exomes": "Exome", "genomes": "Genome"}[dataset],
                               allow_regional=coverage_advisory, check_coverage=not coverage_advisory)
    if problem:
        return finish(problem, stage="dataset")
    # Recognized QC filters are advisory; unknown filters and invalid facts block.
    for name in ("exomes", "genomes"):
        row = datasets.get(name) or {}
        if row.get("presence") == "PRESENT":
            problem = _dataset_problem(row, name, allow_regional=coverage_advisory, check_coverage=not coverage_advisory)
            if problem:
                return finish(problem, stage="dataset")
            if (row["ac"] > joint["ac"] or row["an"] > joint["an"]
                    or (joint["ac"] == 0 and row["ac"] > 0)):
                return finish("Conteggi Joint discordanti dai dati " + name, stage="dataset")
    if rule.get("requires_sex_specific"):
        sex = rule.get("sex")
        if not sex:
            if code == "PM2":
                result["missing_profile_data"] = dict(field="sex")
            return finish("La specifica richiede dati separati per sesso, non acquisiti da questo adattatore")

        def missing_stratum(row, reason):
            if code == "PM2" and rule["metric"] in {"AF", "AC"}:
                contradiction = conditions.partial_sex_comparison(rule, row, _counts)
                if contradiction is True:
                    return finish("I conteggi disponibili per sesso escludono la rarità richiesta", "NOT_MET")
                if contradiction is False:
                    result["missing_profile_data"] = dict(sex=sex, substitute="COMBINED_SEX")
            return finish(reason)

        def incomplete(stratum):
            return stratum is None or (code == "PM2" and rule["metric"] == "AF"
                                      and set(rule["populations"]) - {group["id"] for group in stratum["populations"]})

        if sex == "XX":
            hemi = joint.get("ac_hemi")
            if type(hemi) is not int or hemi < 0:
                if hemi is None and code == "PM2":
                    result["missing_profile_data"] = dict(field="ac_hemi")
                return finish("Conteggio globale di emizigoti richiesto non disponibile")
            if hemi > 0:
                return finish("La specifica richiede assenza di emizigoti", "NOT_MET")
        selected = conditions.sex_stratum(joint, sex, _counts)
        if incomplete(selected):
            return missing_stratum(joint, "Conteggi per sesso mancanti o non coerenti con il totale")
        if sex == "XX" and any(group.get("id") == "XY" and group["ac"] > 0 for group in joint["populations"]):
            return finish("Osservazioni maschili discordanti con l'assenza di emizigoti richiesta", "NOT_MET")
        sex_datasets = {}
        for name, source in datasets.items():
            if name != "joint" and source.get("presence") == "PRESENT":
                stratum = conditions.sex_stratum(source, sex, _counts)
                if incomplete(stratum):
                    return missing_stratum(source, "Dati per sesso non valutabili nel dataset " + name)
                if sex == "XX" and (source.get("ac_hemi", 0) or any(group.get("id") == "XY" and group["ac"] > 0 for group in source["populations"])):
                    return finish("Osservazioni maschili nel dataset " + name + " discordanti con l'assenza richiesta", "NOT_MET")
                sex_datasets[name] = stratum
        joint, datasets = selected, sex_datasets
        result["sex"] = sex
    if rule.get("required_subset") and joint.get("subset") != rule["required_subset"]:
        return finish("La specifica richiede il subset " + rule["required_subset"] + ": non sostituibile con Joint non filtrato")
    gate = conditions.gates(rule, joint, datasets, check_coverage=not numerical_only)
    if gate:
        return finish(*gate)
    for key, count_key in (("maximum_homozygotes", "ac_hom"), ("maximum_hemizygotes", "ac_hemi"),
                           ("maximum_homo_hemizygotes", None)):
        if key in rule:
            if count_key is None:
                continue  # Combined Joint bound is already checked by conditions.gates.
            count = joint.get(count_key)
            if type(count) is not int or count < 0:
                if code == "PM2" and count is None:
                    result["missing_profile_data"] = dict(field=count_key)
                return finish("Conteggio richiesto non disponibile: " + count_key)
            if count > rule[key]:
                return finish("Superato il limite previsto per " + count_key, "NOT_MET")
    populations = joint.get("populations") or []
    if not isinstance(populations, list) or any(not isinstance(row, dict) or not isinstance(row.get("id"), str) for row in populations):
        return finish("Popolazioni mancanti o non valide")
    # GraphQL includes overlapping totals and sex strata (including repeated
    # XX/XY rows). Only disjoint ancestry rows can be used as populations; keep
    # the original complete source table in the audit evidence below. HGDP and
    # 1KG subgroups overlap these ancestries and must not be counted twice.
    populations = [row for row in populations if row["id"] not in {"", "XX", "XY"}
                   and not row["id"].endswith(("_XX", "_XY"))
                   and not row["id"].startswith(("hgdp:", "1kg:"))
                   and not (release in {"2.1.1", "3.1", "3.1.2"} and "_" in row["id"])]
    if len({row["id"] for row in populations}) != len(populations):
        return finish("Popolazioni mancanti o duplicate")
    by_id = {row.get("id"): row for row in populations}
    for key, count_key in (("maximum_homozygotes", "ac_hom"), ("maximum_hemizygotes", "ac_hemi"),
                           ("maximum_homo_hemizygotes", None)):
        if key not in rule:
            continue
        # Joint is authoritative, but an explicit contradictory observation
        # in another dataset/group cannot support "no observed homozygotes".
        observations = populations + [row for name, row in datasets.items()
            if name != "joint" and isinstance(row, dict) and row.get("presence") == "PRESENT"]
        for name in ("exomes", "genomes"):
            row = datasets.get(name) or {}
            if row.get("presence") == "PRESENT":
                groups = row.get("populations") or []
                if not isinstance(groups, list) or any(not isinstance(group, dict) for group in groups):
                    return finish("Conteggi di genotipi delle popolazioni non validi: " + name)
                observations.extend(groups)
        for row in observations:
            values = [row.get(count_key)] if count_key else [row.get("ac_hom"), row.get("ac_hemi")]
            known = [value for value in values if value is not None]
            if any(type(value) is not int or value < 0 for value in known):
                return finish("Conteggio di genotipi non valido")
            count = sum(known) if known else None
            if count is None:
                continue  # Additional rows need not repeat the verified Joint count.
            if type(count) is not int or count < 0:
                return finish("Conteggio di genotipi non valido: " + str(count_key))
            if count > rule[key]:
                return finish("Osservazione discordante con il limite previsto per " + (count_key or "homo/hemizygotes"), "NOT_MET")
    if rule.get("check_all_populations") or "maximum_population_ac" in rule:
        # A high founder-group AF must not be diluted by the global denominator.
        counts = [_counts(group) for group in populations]
        if (any(item is None for item in counts) or sum(item[0] for item in counts) != joint["ac"]
                or sum(item[1] for item in counts) > joint["an"]
                or {"oth", "remaining"} <= set(by_id)):
            return finish("Conteggi delle ascendenze incompleti o non coerenti con Joint")
    if "maximum_population_ac" in rule and any(group["ac"] > rule["maximum_population_ac"] for group in populations):
        group = max(populations, key=lambda item: item["ac"])
        result.update(population=group["id"], ac=group["ac"], an=group["an"], calculation=dict(failed_condition=dict(
            name="maximum_population_ac", status="NOT_MET", metric="AC", operator="<=",
            threshold=rule["maximum_population_ac"], value=group["ac"], population=group["id"],
            ac=group["ac"], an=group["an"], observed_af=group["af"])))
        return finish("Superato il conteggio massimo nella popolazione " + group["id"] + ": AC=" + str(group["ac"])
                      + " (massimo " + str(rule["maximum_population_ac"]) + ")", "NOT_MET")
    if code == "PM2" and joint["ac"] == 0:
        # Neither a null lookup nor regional coverage alone verifies absence.
        if (joint.get("absence_evaluable") is not True or not joint.get("absence_source")
                or not numerical_only and (joint.get("coverage") or {}).get("adequate") is not True):
            return finish("Assenza non verificata: servono AN all-sites, fonte e valutabilità del sito/allele")
    if rule.get("missing_faf_metric") and joint.get("grpmax_faf95") is None:
        fallback = {key: value for key, value in rule.items() if key not in {"missing_faf_metric", "missing_faf_populations"}}
        fallback.update(metric=rule["missing_faf_metric"], populations=rule["missing_faf_populations"])
        if code == "PM2":
            fallback["check_all_populations"] = True
        row = _evaluate_rule(code, fallback, joint, datasets, profile, release, dataset=dataset,
                             numerical_only=numerical_only)
        if advisories:
            row.update(coverage_advisories=advisories, warnings=list(advisories.values()))
        row["faf_source"] = "SOURCE_SPECIFIED_RAW_AF_FALLBACK"
        return row
    special = conditions.compare(rule, joint, counts=_counts, populations=by_id)
    if special is not None:
        result.update(special)
        return result
    if rule["metric"] == "AF_UPPER95":
        result.update(_upper_confidence(rule, joint, by_id))
        return result
    if rule["metric"] == "FAF95":
        value, population = joint.get("grpmax_faf95"), joint.get("grpmax_faf95_population")
        restricted = rule.get("faf_populations")
        if restricted and population in faf.ELIGIBLE and population not in restricted:
            value, population = None, None  # Recompute the explicitly permitted groups.
        if value is None and (population is None or isinstance(population, str) and population in faf.ELIGIBLE):
            reconstructed = faf.reconstruct(joint, by_id, release, _counts)
            result.update({key: value for key, value in reconstructed.items() if key != "error"})
            if reconstructed.get("error"):
                return finish(reconstructed["error"])
            calculation = reconstructed["faf_calculation"]
            if restricted:
                calculation["populations"] = [row for row in calculation["populations"] if row["population"] in restricted]
                calculation["lower"] = max(row["lower"] for row in calculation["populations"])
                calculation["upper"] = max(row["upper"] for row in calculation["populations"])
                calculation["excluded_populations"] = sorted(set(calculation["excluded_populations"]) | (faf.ELIGIBLE - set(restricted)))
            # Choose the conservative endpoint for the criterion's direction.
            endpoint = "upper" if code == "PM2" else "lower"
            chosen = max(calculation["populations"], key=lambda row: (row[endpoint], row["ac"] > 0, row["population"]))
            value, population = chosen[endpoint], chosen["population"]
            result.update(value=value, population=population, ac=chosen["ac"], an=chosen["an"])
            lower, upper = calculation["lower"], calculation["upper"]
            if code == "PM2" and any(row["an"] < rule["minimum_an"] for row in calculation["populations"]):
                return finish("FAF95 ricalcolata: AN insufficiente in una popolazione idonea per confermare rarità")
            if code == "PM2":
                certain = COMPARISONS[rule["operator"]](upper, rule["threshold"])
                impossible = not COMPARISONS[rule["operator"]](lower, rule["threshold"])
            else:
                certain = COMPARISONS[rule["operator"]](lower, rule["threshold"])
                impossible = not COMPARISONS[rule["operator"]](upper, rule["threshold"])
                if "maximum_threshold" in rule:
                    certain &= COMPARISONS[rule["maximum_operator"]](upper, rule["maximum_threshold"])
                    impossible |= not COMPARISONS[rule["maximum_operator"]](lower, rule["maximum_threshold"])
            if not certain and not impossible:
                return finish("FAF95 ricalcolata: soglia nell'intervallo di precisione del metodo; acquisire la FAF95 ufficiale")
        else:
            result["faf_source"] = "GNOMAD"
        group = by_id.get(population)
        if not rules.number(value) or not 0 <= value <= 1 or not group or not _counts(group):
            return finish("FAF95 Grpmax ufficiale o conteggi della sua popolazione non disponibili")
        result.update(value=value, population=population)
        ac, an, af = _counts(group)
        result.update(ac=ac, an=an)
        if population in {"ami", "asj", "fin", "oth", "remaining"} or release in {"3.1", "3.1.2"} and population == "mid":
            return finish("Popolazione non idonea alla FAF95 Grpmax clinica")
        if ac > joint["ac"] or an > joint["an"] or value > af:
            return finish("FAF95 e conteggi della popolazione non coerenti")
        if an < rule["minimum_an"]:
            return finish("AN insufficiente nella popolazione che sostiene la FAF95")
        if ac < rule.get("minimum_ac", 1):
            return finish("AC insufficiente nella popolazione che sostiene la FAF95")
    else:
        if joint["an"] < rule["minimum_an"]:
            return finish("AN del sito insufficiente")
        estimates = [(joint["af"], None, joint["ac"], joint["an"])]
        for population in rule["populations"]:
            group = by_id.get(population)
            counts = _counts(group) if group else None
            if not counts or counts[1] < rule["minimum_an"]:
                if code == "PM2" and group is None:
                    result["missing_profile_data"] = dict(population=population)
                return finish("Dati insufficienti nella popolazione richiesta: " + population)
            ac, an, af = counts
            if ac > joint["ac"] or an > joint["an"]:
                return finish("Conteggi della popolazione non coerenti con Joint")
            estimates.append((af, population, ac, an))
        if rule.get("check_all_populations"):
            for name, group in by_id.items():
                if name not in rule["populations"]:
                    ac, an, af = _counts(group)  # Complete/reconciled table checked above.
                    estimates.append((af, name, ac, an))
        value, population, ac, an = max(estimates, key=lambda item: item[0])
        result.update(value=value, population=population, ac=ac, an=an)
        # A valid separate observation above the rarity threshold cannot be hidden by Joint.
        for name in ("exomes", "genomes"):
            row = datasets.get(name) or {}
            if row.get("presence") != "PRESENT":
                continue
            values = [(row["af"], None, row["ac"], row["an"])]
            for group in row.get("populations") or []:
                if group.get("id") in rule["populations"]:
                    counts = _counts(group)
                    if not counts or counts[1] < rule["minimum_an"]:
                        return finish("Dati " + name + " insufficienti per confermare rarità")
                    values.append((counts[2], group["id"], counts[0], counts[1]))
            observed = max(values, key=lambda item: item[0])
            if not COMPARISONS[rule["operator"]](observed[0], rule["threshold"]):
                if code == "PM2" and numerical_only and observed[3] >= rule["minimum_an"]:
                    result.update(value=observed[0], population=observed[1], ac=observed[2], an=observed[3], dataset=name)
                    return finish("Frequenza osservata oltre la soglia PM2 nel dataset " + name, "NOT_MET")
                return finish("Rarità Joint non confermata dai dati " + name)
    met = COMPARISONS[rule["operator"]](value, rule["threshold"])
    if "maximum_threshold" in rule:
        met = met and COMPARISONS[rule["maximum_operator"]](value, rule["maximum_threshold"])
    return finish("Confronto con la soglia del profilo " + profile["id"] + (" soddisfatto" if met else " non soddisfatto"),
                  "MET" if met else "NOT_MET")


def _quantitative_pm2(rule, joint, datasets, profile, release, regional_problem):
    """Reject numerical non-rarity before testing coverage for activation.

    The first pass still verifies FILTER, counts, AN, ancestry and source/rule
    constraints. Its MET is provisional and can never be transferred directly.
    """
    numerical = _evaluate_rule("PM2", rule, joint, datasets, profile, release, numerical_only=True)
    if numerical["status"] == "NOT_MET":
        row = numerical
    else:
        row = _evaluate_rule("PM2", rule, joint, datasets, profile, release)
        if regional_problem and row["status"] != "NOT_MET":
            row.pop("missing_profile_data", None)
            if row["status"] == "MET" or "Flag di qualità" in row["reason"]:
                row["reason"] = regional_problem
            else:
                row["reason"] += "; " + regional_problem
            row.update(status="NOT_EVALUABLE", evaluation_stage="dataset")
        if numerical["status"] == "MET" and row["status"] == "NOT_EVALUABLE":
            row["reason"] = "Soglia numerica PM2 soddisfatta; " + row["reason"]
    row["calculation"] = {**row.get("calculation", {}), "frequency_before_quality": {
        **{key: numerical.get(key) for key in ("status", "metric", "value", "population", "ac", "an",
                                              "threshold", "operator", "dataset", "reason")},
        "quality_checks_required_for_activation": numerical["status"] != "NOT_MET"}}
    failed_condition = (numerical.get("calculation") or {}).get("failed_condition")
    if failed_condition:
        row["calculation"]["frequency_before_quality"]["failed_condition"] = copy.deepcopy(failed_condition)
    return row


def _combined_sex_rule(rule):
    return {key: value for key, value in rule.items() if key not in {"requires_sex_specific", "sex"}}


def _pm2_combined_sex(row, sex):
    row.setdefault("calculation", {}).update(policy_basis=COMBINED_SEX_POLICY, source=absence.LOCAL_POLICY_SOURCE,
                                               fallback_from="sex_specific", requested_sex=sex)
    basis = ("Usata l'assenza verificata nella coorte complessiva XX + XY" if row.get("route") == "COVERED_ABSENCE"
             else "Usati i dati gnomAD complessivi XX + XY")
    row.setdefault("warnings", []).append(
        f"Dati gnomAD separati per {sex} incompleti. {basis} secondo la regola locale HELPER.")
    return row


def evaluate(identity, packet, profile=None, *, policy_coverage=None, founder_review=None):
    """Return all three outcomes and at most one transferable population criterion."""
    if profile is not None:
        profile = rules.validate(profile)
        if (profile["gene"], profile["disease"], [profile["inheritance"]]) != (
                identity.get("gene"), identity.get("disease"), identity.get("inheritance")):
            raise ValueError("Il profilo delle frequenze non corrisponde al contesto selezionato")
    packet = packet or {}
    data = packet.get("data") or {}
    if "cohorts" in data:
        from helper_next.core.acmg_population_historical import evaluate as evaluate_historical
        return evaluate_historical(identity, packet, profile, policy_coverage=policy_coverage, founder_review=founder_review)
    datasets = data.get("datasets") or {}
    joint = datasets.get("joint") or {}
    scope_identity, scope_projection, projection_error = _scope_identity(identity, data)
    scope_error = _scope(scope_identity)
    error = projection_error or scope_error
    stage = "source" if projection_error else "profile"
    if packet.get("status") != "AVAILABLE" or data.get("error"):
        stage = "source"
        error = packet.get("reason") or {
            "NOT_QUERIED": "Dati gnomAD non presenti in cache: acquisire i dati gnomAD",
            "UNSUPPORTED": "Allele o proiezione non supportati dall'adattatore gnomAD",
            "ERROR": "Acquisizione dei dati gnomAD non riuscita: riprovare l'acquisizione",
        }.get(packet.get("status"), "Dati gnomAD non disponibili")
    elif not data.get("release"):
        stage = "source"
        error = "Release gnomAD non documentata nei dati ricevuti"
    blocking_flags = annotation_flags.blocking(data.get("variant_flags", []), allow_regional=True)
    if blocking_flags:
        stage = "dataset"
        error = "Flag di qualità gnomAD da verificare: " + ", ".join(map(str, blocking_flags))
    if profile and data.get("release") and data["release"] not in profile["gnomad_releases"]:
        stage = "source"
        error = "Il profilo non è stato verificato per questa release gnomAD"
    reference, alternate = identity.get("reference", ""), identity.get("alternate", "")
    if (not reference or not alternate or set(reference + alternate) - set("ACGT")
            or max(len(reference), len(alternate)) > 50):
        stage = "source"
        error = "Questo valutatore supporta soltanto SNV e piccoli alleli espliciti fino a 50 basi"
    allele = "|".join(str(identity.get(key, "")) for key in ("assembly", "chromosome", "position", "reference", "alternate"))
    excluded = bool(profile and allele in profile.get("excluded_alleles", []))
    flag_lists = [data.get("variant_flags"), data.get("flags"),
                  *(row.get("flags") for row in datasets.values() if isinstance(row, dict))]
    regional_problem = annotation_flags.region_problem(*flag_lists)
    results = []
    for code in rules.CODES:
        rule = (profile or {}).get("criteria", {}).get(code)
        if not rule or error or excluded:
            unavailable = (profile or {}).get("unavailable_criteria", {}).get(code)
            row = dict(code=code, status="NOT_EVALUABLE", strength=None,
                       metric=(rule or {}).get("metric", "AF" if code == "PM2" else "FAF95"),
                       value=None, population=None, ac=None, an=None, threshold=None, operator=None, dataset="joint",
                       evaluation_stage=stage if rule else "profile",
                       reason=(error if rule else unavailable or (policy_coverage or {}).get("reason") or error)
                       or "Profilo clinico validato non disponibile per questo criterio")
            if excluded or (unavailable or "").startswith("Non applicabile"):
                row.update(status="EXCLUDED", reason="Allele escluso dal profilo: revisione richiesta")
                row.update(evaluation_stage="profile", reason=unavailable or row["reason"])
        else:
            if code == "PM2" and data.get("retrieval_status") == "NOT_FOUND" and absence.supports_rule(rule):
                row = absence.evaluate(identity, data, profile=profile, rule=rule if not regional_problem else None)
                if regional_problem and (row["status"] == "MET" or row.get("evaluation_stage") == "dataset"):
                    row.update(status="NOT_EVALUABLE", reason=regional_problem, evaluation_stage="dataset")
            elif code == "PM2":
                sex = rule.get("sex")
                combined = _combined_sex_rule(rule) if sex and rule.get("requires_sex_specific") else None
                if (combined and data.get("retrieval_status") == "NOT_FOUND"
                        and absence.supports_rule(combined) and not regional_problem):
                    row = absence.evaluate(identity, data, profile=profile, rule=combined)
                    if row["status"] == "MET":
                        _pm2_combined_sex(row, sex)
                else:
                    row = _quantitative_pm2(rule, joint, datasets, profile, data.get("release"), regional_problem)
                    if (combined and row["status"] == "NOT_EVALUABLE"
                            and (row.get("missing_profile_data") or {}).get("substitute") == "COMBINED_SEX"):
                        known = [conditions.partial_sex_comparison(rule, item, _counts)
                                 for item in (joint, *(datasets.get(name) or {} for name in ("exomes", "genomes")))
                                 if item.get("presence") == "PRESENT"]
                        if True in known:
                            row.pop("missing_profile_data", None)
                            row.update(status="NOT_MET", reason="I conteggi disponibili per sesso escludono la rarità richiesta")
                        elif None not in known:
                            combined_result = _quantitative_pm2(combined, joint, datasets, profile, data.get("release"), regional_problem)
                            if rule["metric"] == "AC" and rule["threshold"] == 0 and combined_result["status"] == "NOT_MET":
                                combined_result.update(status="NOT_EVALUABLE", evaluation_stage="evidence",
                                                       missing_profile_data={"sex": sex},
                                                       reason=f"AC complessivo positivo. L'assenza nel gruppo {sex} resta da verificare")
                            row = _pm2_combined_sex(combined_result, sex)
                        else:
                            row.pop("missing_profile_data", None)
                            row.update(evaluation_stage="dataset", reason="Conteggi per sesso discordanti in una delle coorti gnomAD")
                    row["route"] = "QUANTITATIVE"
            else:
                row = _evaluate_rule(code, rule, joint, datasets, profile, data.get("release"))
            if rule.get("requires_founder_exclusion") or rule.get("requires_source_review"):
                from helper_next.core.acmg_population_reviews import review_key
                reviewed = (isinstance(founder_review, dict) and founder_review.get("key") == review_key(identity, profile)
                            and founder_review.get("reference") and founder_review.get("note"))
                if rule.get("requires_source_review"):
                    if reviewed and founder_review.get("state") == "EXCEPTION":
                        row.update(status="EXCLUDED", evaluation_stage="review",
                                   reason="Eccezione della specifica documentata")
                    elif row["status"] == "MET" and not (reviewed and founder_review.get("state") == "CLEARED"):
                        row.update(status="NOT_EVALUABLE", evaluation_stage="review", reason="Serve documentare le condizioni e le eccezioni alleliche della specifica")
                elif reviewed and founder_review.get("state") == "FOUNDER":
                    row.update(status="EXCLUDED", evaluation_stage="review",
                               reason="Variante patogenetica fondatrice: BA1/BS1 esclusi dalla specifica InSiGHT")
                elif row["status"] == "MET" and not (reviewed and founder_review.get("state") == "NOT_FOUNDER"):
                    row.update(status="NOT_EVALUABLE", evaluation_stage="review", reason="Documentare che la variante non è una variante patogenetica fondatrice")
        results.append(row)
    by_code = {row["code"]: row for row in results}
    if by_code["BA1"]["status"] == "MET" and by_code["BS1"]["status"] == "MET":
        by_code["BS1"].update(status="SUPERSEDED", reason="BA1 già soddisfatto: BS1 non viene conteggiato")
    warnings = annotation_flags.warnings(*flag_lists)
    for name, source in datasets.items():
        warnings.extend(annotation_flags.filter_warnings((source or {}).get("filters"), name.upper()))
    if data.get("filters") != joint.get("filters"):
        warnings.extend(annotation_flags.filter_warnings(data.get("filters"), "fonte"))
    if DISCREPANCY in (joint.get("filters") or []):
        warnings.append(DISCREPANCY_WARNING)
    coverage_advisories = by_code["PM2"].get("coverage_advisories", {})
    coverage_warnings = {}
    for name, source in datasets.items():
        coverage = (source or {}).get("coverage") or {}
        if coverage.get("available") is True and coverage.get("adequate") is False:
            coverage_warnings[name] = (COVERAGE_WARNING_PREFIX + _coverage_problem(coverage, name.upper())
                                       + ". Avviso non bloccante per BA1/BS1.")
    for row in results:
        if row.get("missing_profile_data"):
            row.setdefault("warnings", []).append("Dato obbligatorio del profilo indisponibile: " + row["reason"])
        local_warnings = [warning for name, warning in coverage_warnings.items()
                          if row["code"] != "PM2" or name not in coverage_advisories]
        combined = list(dict.fromkeys(row.get("warnings", []) + warnings + local_warnings))
        if combined:
            row["warnings"] = combined
            row["reason"] += "; avviso: " + "; ".join(combined)
    warnings = list(dict.fromkeys(warnings + [warning for row in results for warning in row.get("warnings", [])]))
    conflict = (by_code["PM2"]["status"] == "MET" and any(by_code[code]["status"] == "MET" for code in ("BA1", "BS1")))
    criteria = []
    if not conflict:
        for row in results:
            if row["status"] == "MET":
                calculation = row.get("calculation") or {}
                source = (calculation["source"] if calculation.get("policy_basis") in {absence.LOCAL_POLICY_BASIS, COMBINED_SEX_POLICY}
                          else profile["source"])
                criteria.append(dict(code=row["code"], strength=row["strength"], origin="POPULATION_EVALUATED",
                                     source=source[:1000], note=criterion_note(row)))
    # Retain the complete reviewed policy with its epidemiological provenance.
    evidence = {name: {key: value for key, value in row.items() if key in {
        "presence", "ac", "an", "af", "ac_hom", "ac_hemi", "filters", "flags", "populations", "coverage",
        "grpmax_faf95", "grpmax_faf95_population", "absence_evaluable", "absence_source", "unreliable", "subset"}}
        for name, row in datasets.items() if isinstance(row, dict)}
    selected_datasets = {rule.get("dataset_by_release", {}).get(data.get("release"), "joint")
                         for rule in (profile or {}).get("criteria", {}).values()}
    selected_dataset = next(iter(selected_datasets)) if len(selected_datasets) == 1 else "joint"
    active_datasets = {row.get("dataset", "joint") for row in results if row["status"] == "MET"}
    if len(active_datasets) == 1:
        selected_dataset = next(iter(active_datasets))
    result = dict(version=VERSION, identity=copy.deepcopy(identity), profile=profile, dataset=selected_dataset, release=data.get("release"),
                  # Evidence is JSON data. A JSON copy avoids walking thousands
                  # of population cells in Python while keeping it independent.
                  evidence=json.loads(json.dumps(evidence, allow_nan=False)),
                  source_url=data.get("source_url"), guidance_url=GUIDANCE, results=results, criteria=criteria,
                  requires_review=conflict, warnings=warnings + (["Esiti discordanti tra criteri di frequenza"] if conflict else []))
    result["source_summary"] = dict(status=packet.get("status", "NOT_QUERIED"),
                                  retrieval_status=data.get("retrieval_status"),
                                  message=packet.get("reason") or data.get("message"),
                                  variant_flags=copy.deepcopy(data.get("variant_flags") or []),
                                  region_coverage=copy.deepcopy(data.get("region_coverage")),
                                  covered_absence=copy.deepcopy(data.get("covered_absence")),
                                  allele={key: data.get(field) for key, field in zip(
                                      ("assembly", "chromosome", "position", "reference", "alternate"),
                                      ("reference_build", "chromosome", "position", "reference", "alternate"))})
    if scope_projection is not None:
        result["source_summary"]["scope_projection"] = scope_projection
    # Reacquiring identical public facts must not invalidate a worksheet save.
    if result["source_summary"]["region_coverage"]:
        result["source_summary"]["region_coverage"].pop("retrieved_at", None)
    if policy_coverage is not None:
        result["policy_coverage"] = copy.deepcopy(policy_coverage)
    if profile and any(rule.get("requires_founder_exclusion") or rule.get("requires_source_review") for rule in profile["criteria"].values()):
        result["founder_review"] = copy.deepcopy(founder_review)
    result["evidence_id"] = digest(result)["value"]
    for row in criteria:
        row["population_evidence_id"] = result["evidence_id"]
    return result


def context_conflicts(evaluation, criteria):
    """Recheck criteria-dependent source caveats on preview, save and auto views."""
    from helper_next.core import acmg_classification as classification
    other = [{"code": row["code"], "strength": row["strength"]} for row in criteria if row["code"] != "PM2"]
    codes = {row["code"] for row in criteria}
    conflicts = {}
    for code, rule in (evaluation.get("profile") or {}).get("criteria", {}).items():
        if code not in codes:
            continue
        if rule.get("not_with_benign_classification") and classification.combine(other)["classification"] == "BENIGN":
            conflicts[code] = "La specifica esclude PM2 quando le altre evidenze classificano la variante come benigna"
        if codes & set(rule.get("not_with_criteria", [])):
            conflicts[code] = "Combinazione esclusa dalla specifica: " + code + " / " + ", ".join(sorted(codes & set(rule["not_with_criteria"])))
    return conflicts
