"""Combine independent historical cohorts without pooling counts or releases."""
import copy
import math

from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_absence as absence
from helper_next.core import acmg_population_flags as annotation_flags
from helper_next.core.acmg_digest import digest
from helper_variants import gnomad_frequency as frequency
from helper_variants import gnomad_non_cancer as source


def needs_full_cohort(identity, profile, cohorts):
    """Use the full cohort when a required BRCA lookup is unavailable."""
    rule = (profile or {}).get("criteria", {}).get("PM2", {})
    names = rule.get("paired_absence_sources", [])
    if (not names or profile.get("parameters", {}).get("cspec_id") not in {"GN092", "GN097"}
            or any(len(identity[key]) != 1 for key in ("reference", "alternate"))):
        return False
    lookups = [cohorts.get(name) or {} for name in names]
    return (any(item.get("status") in {None, "NOT_QUERIED", "ERROR"} for item in lookups)
            and not any(item.get("status") == "AVAILABLE" and item.get("retrieval_status") == "FOUND" for item in lookups))


def _full_cohort_pm2(identity, profile, packet):
    """Apply the BRCA absence and regional-depth checks to the alternate cohort."""
    rule = profile["criteria"]["PM2"]
    local_rule = {key: rule[key] for key in ("threshold", "metric", "operator", "minimum_an", "strength")}
    local_profile = {**profile, "policy_type": "LOCAL_OVERRIDE", "source": absence.LOCAL_POLICY_SOURCE,
                     "gnomad_releases": [frequency.FREQUENCY_RELEASE], "criteria": {"PM2": local_rule}}
    evaluation = population.evaluate(identity, packet, local_profile)
    result = next(row for row in evaluation["results"] if row["code"] == "PM2")
    result["reason"] = result["reason"].split("; avviso: ", 1)[0]
    warnings = [
        f"Usata la coorte completa gnomAD {frequency.FREQUENCY_RELEASE} per PM2 secondo la regola locale HELPER. "
        "Almeno una ricerca nel subset storico non-cancer è indisponibile.",
        *(warning for warning in result.get("warnings", []) if warning.startswith(
            (annotation_flags.WARNING_PREFIX, annotation_flags.REGIONAL_WARNING_PREFIX, annotation_flags.FILTER_WARNING_PREFIX))),
    ]
    if result["status"] == "MET":
        calculation = result.get("calculation") or {}
        region = evaluation["source_summary"].get("region_coverage") or {}
        coverage = {}
        for name, locus in calculation.get("datasets", {}).items():
            measured = (region.get("datasets") or {}).get(name) or {}
            mean, minimum, fraction = (measured.get(key) for key in ("mean", "mean_min", "over_20_min"))
            size = region["stop"] - region["start"] + 1
            if (measured.get("status") in {"ADEQUATE", "LOW"}
                    and measured.get("available") is True and measured.get("positions_evaluated") == size
                    and measured.get("positions_expected") == size
                    and all(population.rules.number(value) for value in (mean, minimum, fraction))
                    and mean >= rule["minimum_coverage"] and 0 <= minimum <= mean and 0 <= fraction <= 1):
                coverage[name] = {**locus, "scope": "REGION", "start": region["start"], "stop": region["stop"],
                                  "mean": mean, "mean_min": minimum, "over_20_min": fraction,
                                  "positions_evaluated": size, "depth_advisory": minimum < absence.PM2_OPTIMAL_DEPTH,
                                  "fraction_advisory": fraction < frequency.MIN_OVER_20}
                advisory = absence.coverage_warning(coverage[name], {"exomes": "Esomi", "genomes": "Genomi"}[name])
                if advisory:
                    warnings.append(advisory)
        if coverage:
            result.update(dataset=next(iter(coverage)) if len(coverage) == 1 else "joint",
                          reason=f"PM2_Supporting per assenza nella coorte completa gnomAD {frequency.FREQUENCY_RELEASE}"
                                 f" e profondità media regionale ≥{rule['minimum_coverage']:g}×. AF operativa pari a 0 per PM2")
            calculation.update(datasets=coverage, coverage_requirement={"minimum_mean": rule["minimum_coverage"],
                                                                       "operator": ">="},
                               coverage_fraction_advisory_datasets=[name for name, item in coverage.items()
                                                                    if item["fraction_advisory"]])
        else:
            result.update(status="NOT_EVALUABLE", value=None, ac=None, an=None,
                          evaluation_stage="evidence", calculation={},
                          reason=f"Assenza e profondità media regionale ≥{rule['minimum_coverage']:g}× non documentate "
                                 "nella coorte completa gnomAD")
    result.setdefault("calculation", {}).update(policy_basis=absence.LOCAL_POLICY_BASIS, source=absence.LOCAL_POLICY_SOURCE,
                                               fallback_from="non_cancer", gnomad_release=frequency.FREQUENCY_RELEASE)
    result["warnings"] = warnings
    return result, evaluation


def _absence(identity, rule, cohorts):
    row = dict(code="PM2", status="NOT_EVALUABLE", strength=rule["strength"], metric="AC", value=None,
               population=None, ac=None, an=None, threshold=0, operator="<=", minimum_an=rule["minimum_an"],
               dataset="historical_non_cancer", evaluation_stage="evidence",
               reason="Servono entrambi i dataset storici e copertura regionale indipendente")
    if len(identity.get("reference", "")) != 1 or len(identity.get("alternate", "")) != 1:
        row.update(evaluation_stage="profile", reason="PM2 BRCA non applicabile a inserzioni, delezioni o delins")
        return row
    regional_problem = annotation_flags.region_problem(*[
        flags for cohort in cohorts.values()
        for flags in [cohort.get("variant_flags"), cohort.get("flags"),
                      *((item or {}).get("flags") for item in (cohort.get("datasets") or {}).values())]])
    facts = []
    checks = []
    for name in rule["paired_absence_sources"]:
        cohort = cohorts.get(name) or {}
        specification = source.SOURCES[name]
        data = (cohort.get("datasets") or {}).get(specification["product"]) or {}
        check = dict(code="PM2", dataset=name, status="NOT_EVALUABLE")
        checks.append(check)
        if cohort.get("status") != "AVAILABLE":
            check.update(evaluation_stage="source", reason="Ricerca storica mancante o non verificata")
            continue
        if data.get("presence") == "PRESENT":
            check.update(status="NOT_MET", reason="Variante osservata: anche una singola osservazione non soddisfa PM2 BRCA")
            continue
        cohort_region_problem = annotation_flags.region_problem(cohort.get("variant_flags"), cohort.get("flags"), data.get("flags"))
        if cohort_region_problem:
            check.update(evaluation_stage="dataset", reason=cohort_region_problem)
            continue
        coverage = data.get("coverage") or {}
        mean = coverage.get("mean")
        position = (cohort.get("source_allele") or {}).get("position", 0)
        start, stop = max(1, position - 25), position + 25
        if (not cohort.get("exact_lookup_complete") or cohort.get("retrieval_status") != "NOT_FOUND"
                or not cohort.get("lookup_digest") or data.get("presence") != "NOT_OBSERVED"
                or annotation_flags.blocking(cohort.get("variant_flags", [])) or data.get("subset") != "non_cancer"
                or data.get("release") != specification["release"] or data.get("source_dataset") != specification["dataset"]
                or data.get("source_allele") != cohort.get("source_allele")
                or data.get("ac") is not None or data.get("an") is not None):
            check.update(evaluation_stage="source", reason="Ricerca esatta nel subset non-cancer non verificata")
            continue
        if (coverage.get("scope") != "region" or coverage.get("adequate") is not True
                or coverage.get("positions_evaluated") != stop - start + 1 or coverage.get("positions_expected") != stop - start + 1
                or coverage.get("start") != start or coverage.get("stop") != stop
                or coverage.get("reference_build") != specification["build"]
                or coverage.get("source_dataset") != specification["parent"] or coverage.get("subset") != "all"
                or not isinstance(mean, (int, float)) or isinstance(mean, bool) or not math.isfinite(mean) or mean < rule["minimum_coverage"]
                or not coverage.get("response_digest")):
            check.update(evaluation_stage="evidence", reason="Copertura regionale richiesta non documentata")
            continue
        check.update(status="MET", reason="Ricerca completa e copertura regionale documentate")
        facts.append(dict(dataset=name, mean=mean, coverage_release=coverage.get("coverage_release"),
                          coverage_subset=coverage.get("subset"), start=coverage.get("start"), stop=coverage.get("stop")))
    row["source_results"] = checks
    if any(c["status"] == "NOT_MET" for c in checks):
        row.update(status="NOT_MET", reason="Variante osservata in un dataset storico: anche una singola osservazione non soddisfa PM2 BRCA")
        return row
    if regional_problem:
        row.update(evaluation_stage="dataset", reason=regional_problem)
        return row
    if not all(c["status"] == "MET" for c in checks):
        failed = [check for check in checks if check["status"] == "NOT_EVALUABLE"]
        if any(check.get("evaluation_stage") == "source" for check in failed):
            row["evaluation_stage"] = "source"
        labels = {"v2_1_1_exomes": "Esomi storici", "v3_1_2_genomes": "Genomi storici"}
        row["reason"] = " · ".join(labels.get(check["dataset"], check["dataset"]) + ": " + check["reason"]
                                  for check in failed)
        return row
    row.update(status="MET", value=0, calculation=dict(method="PAIRED_EXACT_LOOKUPS_AND_REGIONAL_COVERAGE", cohorts=facts,
               denominator_inferred=False, coverage_review_required=True),
               reason="Variante non osservata in entrambi i dataset non-cancer, con copertura regionale >=25; verificare applicabilità della copertura del cohort totale al subset non-cancer")
    return row


def evaluate(identity, packet, profile, *, policy_coverage=None, founder_review=None):
    data = packet.get("data") or {}
    expected = source.required_sources(identity)
    cohorts = data.get("cohorts") or {}
    good = {}
    for name in expected:
        item = cohorts.get(name) or {}
        specification = source.SOURCES[name]
        if (source.matches(item, identity, name)
                and item.get("source_allele", {}).get("reference_build") == specification["build"]):
            good[name] = item
    valid_context = (data.get("adapter_version") == source.VERSION and data.get("query_identity") == source._identity(identity)
                     and packet.get("source_id") == "gnomad_non_cancer" and profile is not None and bool(expected)
                     and data.get("release") == "historical_non_cancer" and not data.get("error")
                     and population._scope(identity) is None
                     and not set(identity.get("reference", "") + identity.get("alternate", "")) - set("ACGT"))
    valid = valid_context and packet.get("status") == "AVAILABLE"
    candidates = []
    for name in expected:
        item = good.get(name) or dict(release=source.SOURCES[name]["release"], datasets={})
        evaluated = population.evaluate(identity, dict(status=item.get("status"), data=item), profile,
                                        policy_coverage=policy_coverage, founder_review=founder_review)
        for outcome in evaluated["results"]:
            outcome["dataset"] = name
            for alternative in outcome.get("alternative_results", []):
                alternative["dataset"] = name
        candidates.append(evaluated)
    results = []
    full_evaluation = None
    for code in population.rules.CODES:
        choices = [next(row for row in item["results"] if row["code"] == code) for item in candidates]
        met = [row for row in choices if row["status"] == "MET"]
        chosen = max(met, key=lambda r: {"SUPPORTING": 1, "STRONG": 4, "STAND_ALONE": 8}[r["strength"]]) if met else next(
            (row for row in choices if row["status"] == "NOT_EVALUABLE"), choices[0] if choices else dict(code=code, status="NOT_EVALUABLE", reason="Contesto storico non supportato"))
        chosen = copy.deepcopy(chosen)
        if code == "PM2" and (profile or {}).get("criteria", {}).get(code, {}).get("paired_absence_sources"):
            chosen = _absence(identity, profile["criteria"][code], good)
            from helper_next.core.acmg_population_reviews import review_key
            reviewed = (isinstance(founder_review, dict) and founder_review.get("key") == review_key(identity, profile)
                        and founder_review.get("reference") and founder_review.get("note"))
            if reviewed and founder_review.get("state") == "EXCEPTION":
                chosen.update(status="EXCLUDED", evaluation_stage="review",
                              reason="Condizione della specifica esclusa dalla verifica documentata")
            elif chosen["status"] == "MET" and not (reviewed and founder_review.get("state") == "CLEARED"):
                chosen.update(status="NOT_EVALUABLE", evaluation_stage="review", reason="Assenza e copertura regionale documentate: confermare che la copertura del cohort totale è utilizzabile per il subset non-cancer (Appendix G)")
            full_packet = data.get("full_cohort") or {}
            if (valid_context and chosen["status"] == "NOT_EVALUABLE" and chosen["evaluation_stage"] == "source"
                    and full_packet.get("source_id") == "gnomad_frequency" and full_packet.get("status") == "AVAILABLE"
                    and needs_full_cohort(identity, profile, cohorts)):
                historical_checks = chosen["source_results"]
                chosen, full_evaluation = _full_cohort_pm2(identity, profile, full_packet)
                chosen["source_results"] = historical_checks
        if not valid and not (code == "PM2" and full_evaluation):
            chosen.update(status="NOT_EVALUABLE", evaluation_stage="source", reason="Pacchetto storico o identità non validi")
        chosen.setdefault("source_results", choices)
        results.append(chosen)
    by_code = {r["code"]: r for r in results}
    if by_code["BA1"]["status"] == "MET" and by_code["BS1"]["status"] == "MET":
        by_code["BS1"].update(status="SUPERSEDED", reason="BA1 già soddisfatto")
    conflict = by_code["PM2"]["status"] == "MET" and any(by_code[c]["status"] == "MET" for c in ("BA1", "BS1"))
    evidence = {name: copy.deepcopy((item.get("datasets") or {}).get(source.SOURCES[name]["product"]) or {}) for name, item in good.items()}
    releases = [source.SOURCES[name]["release"] for name in expected]
    if full_evaluation:
        releases.append(frequency.FREQUENCY_RELEASE)
        evidence.update({name: {**row, "release": frequency.FREQUENCY_RELEASE} for name, row in full_evaluation["evidence"].items()})
    active = {r["dataset"] for r in results if r["status"] == "MET"}
    warnings = list(dict.fromkeys(warning for candidate in candidates for warning in candidate.get("warnings", [])
                                  if warning.startswith((annotation_flags.WARNING_PREFIX, annotation_flags.REGIONAL_WARNING_PREFIX,
                                                         annotation_flags.FILTER_WARNING_PREFIX, population.COVERAGE_WARNING_PREFIX))))
    for row in results:
        combined = list(dict.fromkeys(row.get("warnings", []) + warnings))
        if combined:
            row["warnings"] = combined
            missing = [warning for warning in combined if warning not in row["reason"]]
            if missing:
                row["reason"] += "; avviso: " + "; ".join(missing)
    warnings = list(dict.fromkeys(warnings + (by_code["PM2"].get("warnings", []) if full_evaluation else [])))
    result = dict(version=population.VERSION, identity=copy.deepcopy(identity), profile=profile,
        dataset=next(iter(active)) if len(active) == 1 else "historical_non_cancer", release=" / ".join(releases),
        evidence=evidence, results=results, criteria=[], requires_review=bool(conflict), warnings=warnings + (["Esiti discordanti tra dataset storici"] if conflict else []),
        source_url=next((c.get("source_url") for c in good.values()), None), guidance_url=population.GUIDANCE,
        historical_sources={name: {key: copy.deepcopy(value) for key, value in item.items() if key not in {"datasets", "retrieved_at"}} for name, item in good.items()},
        policy_coverage=copy.deepcopy(policy_coverage), founder_review=copy.deepcopy(founder_review))
    if full_evaluation:
        result["source_summary"] = full_evaluation["source_summary"]
        result["source_url"] = full_evaluation["source_url"]
    if not conflict:
        result["criteria"] = [dict(code=r["code"], strength=r["strength"], origin="POPULATION_EVALUATED",
                                  source=absence.LOCAL_POLICY_SOURCE if full_evaluation and r["code"] == "PM2" else profile["source"][:1000],
                                  note=population.criterion_note(r))
                              for r in results if r["status"] == "MET"]
    result["evidence_id"] = digest(result)["value"]
    for criterion in result["criteria"]:
        criterion["population_evidence_id"] = result["evidence_id"]
    return result
