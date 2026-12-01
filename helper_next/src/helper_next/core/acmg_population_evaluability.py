"""Shared dataset checks and compact criterion decision steps for the worksheet and reports."""
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_flags as flags


LABELS = {"exomes": "Esomi", "genomes": "Genomi", "joint": "Joint",
          "v2_1_1_exomes": "Esomi v2.1.1 non-cancer", "v3_1_2_genomes": "Genomi v3.1.2 non-cancer"}
COMBINED = {"minimum_joint_ac", "maximum_ac", "minimum_homozygotes", "maximum_homozygotes",
            "maximum_hemizygotes", "maximum_homo_hemizygotes", "minimum_exome_coverage", "requires_sex_specific"}
FULL_COHORT_DATASETS = {"exomes", "genomes", "joint"}


def _quality(status, reason):
    return dict(status=status, reason=reason)


def _absence_quality(name, row, evaluation, warnings, code):
    """Missing records are not QC failures; require verified absence/coverage."""
    from helper_next.core.acmg_population_absence import component_warnings, coverage_warning
    summary = (evaluation.get("source_summary") or {}) if name in FULL_COHORT_DATASETS else {}
    fact = summary.get("covered_absence") or {}
    warnings = [*warnings, *component_warnings(fact.get("mnv_components", []), name)]
    if not isinstance(row.get("flags", []), list):
        return _quality("BLOCKED", "Flag di qualità non validi per " + LABELS[name])
    blocking = flags.blocking(row.get("flags", []), allow_regional=True)
    if blocking:
        return _quality("BLOCKED", "Flag di qualità della variante: " + ", ".join(map(str, blocking)))
    filters = row.get("filters")
    if filters is not None and not flags.filters_usable(filters):
        return _quality("BLOCKED", flags.filter_problem(filters, LABELS[name]) if isinstance(filters, list)
                        else "Filtri di qualità non validi per " + LABELS[name])
    if row.get("unreliable") or any(row.get(key) is not None for key in ("af", "ac", "an", "ac_hom", "ac_hemi")):
        return _quality("BLOCKED", "Assenza del record discordante con i dati del dataset")
    pm2 = next((r for r in evaluation.get("results", []) if r["code"] == "PM2"), {})
    calculation = pm2.get("calculation") or {}
    qualified = fact.get("datasets", {}) if fact.get("status") == "QUALIFIED" else {}
    covered_route = pm2.get("route") == "COVERED_ABSENCE"
    if covered_route:
        qualified = calculation.get("datasets", {}) if pm2.get("status") == "MET" else {}
    historical = next((r for r in pm2.get("source_results", []) if r.get("dataset") == name), {})
    covered = (name in qualified or (name == "joint" and {"exomes", "genomes"} <= qualified.keys())
               or historical.get("status") == "MET")
    if not covered:
        requirement = calculation.get("coverage_requirement")
        if covered_route and code == "PM2" and pm2["status"] != "MET":
            reason = pm2["reason"]
        elif name == "joint" and qualified:
            reason = "Copertura Joint non confermata: " + ", ".join(
                LABELS[key] for key in ("exomes", "genomes") if key not in qualified) + " non adeguatamente coperti"
        elif requirement and calculation.get("fallback_from") == "non_cancer" and name in FULL_COHORT_DATASETS:
            reason = (f"{LABELS[name]}: serve copertura regionale completa con profondità media "
                      f"{requirement['operator']} {requirement['minimum_mean']:g}×")
        elif requirement and name in fact.get("datasets", {}):
            depth = fact["datasets"][name]["mean_min"]
            reason = (f"{LABELS[name]}: minimo delle profondità medie per base {depth:.2f}× "
                      f"(requisito {requirement['operator']} {requirement['minimum_mean']:g}×)")
        elif qualified and name in {"exomes", "genomes"}:
            coverage = (fact.get("coverage_checks", {}).get(name)
                        or ((summary.get("region_coverage") or {}).get("datasets") or {}).get(name) or {})
            reason = population._coverage_problem({**coverage, "adequate": False,
                "over_20": coverage.get("over_20_min")}, LABELS[name])
            if coverage.get("positions_expected"):
                reason += f"; basi valutate {coverage.get('positions_evaluated', 0)}/{coverage['positions_expected']}"
        else:
            reason = fact.get("reason") or historical.get("reason") or "Assenza del record: ricerca completa e copertura regionale da verificare"
        return _quality("BLOCKED", reason)
    if historical.get("status") == "MET" and (row.get("coverage") or {}).get("subset") == "all" and row.get("subset") == "non_cancer":
        warnings = [*warnings, "Copertura del cohort totale: verificare l'applicabilità al subset non-cancer"]
    if code == "PM2" and name in qualified:
        advisory = coverage_warning(qualified[name], LABELS[name])
        if advisory:
            warnings.append(advisory)
    if warnings:
        return _quality("WARNING", "; ".join(dict.fromkeys(warnings)))
    return _quality("PASS", "Variante non osservata: ricerca completa e copertura regionale adeguata. AF e AC/AN non disponibili")


def _dataset_quality(name, row, evaluation, actual):
    code = actual["code"]
    profile = evaluation.get("profile") or {}
    rule = profile.get("criteria", {}).get(code)
    summary = (evaluation.get("source_summary") or {}) if name in FULL_COHORT_DATASETS else {}
    historical = evaluation.get("historical_sources", {}).get(name) or {}
    fallback = "historical_sources" in evaluation and name in FULL_COHORT_DATASETS
    combined_sex = (actual.get("calculation") or {}).get("policy_basis") == population.COMBINED_SEX_POLICY
    if fallback and code != "PM2":
        return _quality("BLOCKED", "Coorte completa disponibile come fonte alternativa per PM2")
    root_flags = historical.get("variant_flags", summary.get("variant_flags", []))
    warnings = flags.warnings(root_flags, row.get("flags", []))
    warnings.extend(flags.filter_warnings(row.get("filters"), LABELS[name]))
    coverage = row.get("coverage") or {}
    advisory = actual.get("coverage_advisories", {}).get(name)
    if coverage.get("available") is True and coverage.get("adequate") is False:
        warnings.append(advisory or population._coverage_problem(coverage, LABELS[name]))
    blocking = flags.blocking(root_flags, allow_regional=True)
    if blocking:
        return _quality("BLOCKED", "Flag di qualità della variante: " + ", ".join(map(str, blocking)))
    scope = {**evaluation.get("identity", {}), **(
        (summary.get("scope_projection") or {}).get("target", {})
        if (summary.get("scope_projection") or {}).get("status") == "VERIFIED" else {})}
    scope_error = population._scope(scope)
    if scope_error:
        return _quality("BLOCKED", scope_error)
    if summary.get("status") and summary["status"] != "AVAILABLE":
        return _quality("BLOCKED", actual.get("reason") or "Fonte gnomAD non disponibile")
    if summary and not fallback and evaluation.get("release") not in profile.get("gnomad_releases", [evaluation.get("release")]):
        return _quality("BLOCKED", "Il profilo non è stato verificato per questa release gnomAD")
    selection = actual.get("frequency_selection") or {}
    candidates = selection.get("candidates", [])
    candidate = next((item for item in candidates if item.get("dataset") == name), None)
    if name == "joint" and candidates and candidate is None and selection.get("trigger") != "COVERAGE_WARNING_ONLY":
        reason = "Joint frequenza non utilizzabile: confronto eseguito sulle fonti separate"
        if selection.get("flag") == population.DISCREPANCY:
            reason = population.DISCREPANCY_WARNING
        elif actual.get("dataset") == "joint":
            reason = actual.get("reason")
        return _quality("BLOCKED", reason)
    if row.get("presence") == "NOT_OBSERVED":
        if actual.get("route") == "MNV_COMPONENT_AF":
            proxy = actual.get("calculation", {}).get("component_frequencies", {}).get(name)
            if proxy:
                return _quality("WARNING", "AF minima dalle componenti della MNV: " + f"{proxy['minimum']['af']:.8g}")
            return _quality("BLOCKED", "Frequenze utilizzabili per tutte le componenti non disponibili in " + LABELS[name])
        return _absence_quality(name, row, evaluation, warnings, code)
    if actual.get("status") == "EXCLUDED" and actual.get("evaluation_stage") != "review":
        return _quality("BLOCKED", actual["reason"])
    problem = population._dataset_problem(row, LABELS[name], allow_regional=True, check_coverage=False)
    if problem:
        return _quality("BLOCKED", problem)
    if actual.get("missing_profile_data") and name == actual.get("dataset"):
        return _quality("WARNING", _first_reason(actual["reason"]))
    if combined_sex and name == actual.get("dataset"):
        if actual["status"] == "NOT_EVALUABLE":
            return _quality("BLOCKED", actual["reason"])
        return _quality("WARNING", "Usati i conteggi gnomAD complessivi XX + XY secondo la regola locale HELPER")
    if not rule:
        return _quality("WARNING", "AF disponibile, ma il criterio non ha una regola applicabile al contesto. "
                        + actual.get("reason", ""))
    release = row.get("release") or evaluation.get("release")
    product = {"v2_1_1_exomes": "exomes", "v3_1_2_genomes": "genomes"}.get(name, name)
    selected = rule.get("dataset_by_release", {}).get(release)
    if selected and selected != product:
        return _quality("BLOCKED", "La specifica richiede il dataset " + LABELS.get(selected, selected)
                        + "; questo dataset non può sostituirlo per " + code)
    if name != "joint" and COMBINED.intersection(rule) and not historical:
        return _quality("BLOCKED", "La regola " + code + " richiede conteggi Joint o controlli congiunti/per sesso: "
                        "non è valutabile sul solo dataset. L'AF mostrata è il dato della fonte")
    if candidate is not None:
        outcome = candidate
        if code == "PM2" and outcome["status"] != "NOT_MET" and outcome["status"] != "NOT_EVALUABLE":
            region = flags.region_problem(root_flags, row.get("flags", []))
            if region:
                outcome = dict(status="NOT_EVALUABLE", reason=region)
    elif rule.get("paired_absence_sources"):
        # An observation excludes BRCA paired absence; no quantitative zero is inferred.
        outcome = dict(status="NOT_MET", reason="Variante osservata: PM2 per assenza non soddisfatto")
    else:
        selected_rule = {key: value for key, value in rule.items() if key != "dataset_by_release"}
        outcome = population._evaluate_rule(code, selected_rule, row, {}, profile, release,
                                            dataset=product, numerical_only=code == "PM2")
        if code == "PM2" and outcome["status"] != "NOT_MET":
            outcome = population._evaluate_rule(code, selected_rule, row, {}, profile, release, dataset=product)
            region = flags.region_problem(root_flags, row.get("flags", []))
            if region:
                outcome = dict(status="NOT_EVALUABLE", reason=region + "; " + outcome["reason"])
    # Joint retains the engine's corroborating-cohort and combined-count gates.
    # Independent source checks above must not clear those requirements.
    if name == "joint" and candidate is None and actual.get("dataset") == "joint" and actual.get("evaluation_stage") != "review":
        outcome = actual
    if outcome["status"] == "NOT_EVALUABLE":
        return _quality("BLOCKED", outcome["reason"])
    # Criterion warnings aggregate all datasets and ancestry rows. Source quality
    # above is local to this dataset; ancestry warnings belong on their own point.
    if rule.get("requires_source_review") or rule.get("requires_founder_exclusion"):
        if actual.get("status") == "NOT_EVALUABLE" and actual.get("evaluation_stage") in (None, "review"):
            warnings.append("Verifica documentata della specifica ancora richiesta. " + actual.get("reason", ""))
    if warnings:
        if code == "PM2" and outcome["status"] == "NOT_MET":
            warnings.append("PM2 non soddisfatto numericamente: questi avvisi non bloccano l'esito negativo")
        return _quality("WARNING", "; ".join(dict.fromkeys(warnings)))
    return _quality("PASS", "Controlli del dataset superati per " + code
                    + ". La qualità dei dati non indica che la soglia del criterio sia soddisfatta")


def dataset_names(evaluation):
    evidence = evaluation.get("evidence") or {}
    if (evaluation.get("historical_sources") or evaluation.get("dataset") == "historical_non_cancer"
            or any(name.startswith(("v2_", "v3_")) for name in evidence)):
        pm2 = (evaluation.get("profile") or {}).get("criteria", {}).get("PM2", {})
        names = list(dict.fromkeys([*pm2.get("paired_absence_sources", []), *evidence]))
        return [name for name in names if name in LABELS] or ["v2_1_1_exomes"]
    return ["exomes", "genomes", "joint"]


def _first_reason(reason):
    return (reason or "").split("; avviso: ", 1)[0]


def _short_reason(reason):
    if reason.startswith("Assenza non qualificata: nessun dataset con copertura completa"):
        return "Nessun dataset con copertura adeguata alle basi richieste."
    if reason.startswith("PM2 non valutabile con il percorso quantitativo del profilo"):
        return "Variante non osservata. La regola richiede dati quantitativi."
    if reason.startswith(("PM2 non valutabile: lcr", "PM2 non valutabile: segdup")):
        annotations = [name for name in ("LCR", "segdup") if name.casefold() in reason]
        return "Mappabilità da verificare (" + ", ".join(annotations) + ")."
    if reason.startswith("Assenza MNV non qualificata:"):
        return "Assenza delle sostituzioni componenti non verificata."
    if reason.startswith("Variante non osservata nel dataset"):
        return "Frequenza assente nel dataset richiesto."
    if reason.startswith("Massima AF totale PM2 non valutabile: "):
        return reason.removeprefix("Massima AF totale PM2 non valutabile: ").split("; ", 1)[0]
    return reason


def _steps(outcome, checks, evaluation):
    steps = [("profile", "Profilo"), ("source", "Ricerca gnomAD"), ("dataset", "Dataset"), ("evidence", "Evidenza")]
    stop = outcome.get("evaluation_stage") if outcome["status"] == "NOT_EVALUABLE" else None
    status = "EVALUABLE"
    if outcome["status"] == "EXCLUDED":
        stop = outcome.get("evaluation_stage", "profile")
        status = "NOT_APPLICABLE"
    elif outcome["status"] == "NOT_EVALUABLE":
        stop = stop or "evidence"
        status = "REVIEW" if stop == "review" else "NOT_EVALUABLE"
    reason = _first_reason(outcome.get("reason"))
    if outcome["status"] == "MET" and evaluation.get("requires_review"):
        stop, status = "review", "REVIEW"
        reason = "Esiti discordanti tra i criteri di frequenza."
    if stop == "review":
        steps.append(("review", "Verifica richiesta"))
    chosen = outcome.get("dataset")
    route = outcome.get("route")
    fallback = (outcome.get("calculation") or {}).get("fallback_from")
    full_cohort = fallback == "non_cancer"
    retrieval = None if "historical_sources" in evaluation and not full_cohort else (
        evaluation.get("source_summary") or {}).get("retrieval_status")
    if route == "COVERED_ABSENCE":
        used = (outcome.get("calculation") or {}).get("datasets") or {}
        dataset_label = " e ".join(LABELS.get(name, name) for name in used)
    else:
        dataset_label = LABELS.get(chosen, chosen) or ""
    source_message = {"FOUND": "Variante osservata", "NOT_FOUND": "Variante non osservata"}.get(retrieval, "Fonte disponibile")
    evidence_message = "Dati per il confronto disponibili"
    if route == "COVERED_ABSENCE":
        evidence_message = ("Assenza inferita dalle componenti" if outcome.get("calculation", {}).get("component_inference")
                            else "Assenza documentata")
    elif route == "MNV_COMPONENT_AF":
        evidence_message = "AF indiretta dalle componenti"
    messages = {
        "profile": ("Regola locale HELPER" if fallback in {"non_cancer", "sex_specific"} else
                    "VCEP" if (evaluation.get("profile") or {}).get("policy_type") == "VCEP" else "Regola locale o generale"),
        "source": source_message, "dataset": dataset_label,
        "evidence": evidence_message,
    }
    warnings = outcome.get("warnings") or []
    missing_profile_data = outcome.get("missing_profile_data")
    items = []
    blocked = False
    for key, label in steps:
        if blocked:
            item = dict(id=key, label=label, status="SKIPPED", text="")
        elif key == stop:
            item = dict(id=key, label=label, status="WARNING" if missing_profile_data else "BLOCKED",
                        text=_short_reason(reason))
            candidates = (outcome.get("frequency_selection") or {}).get("candidates", [])
            if key == "dataset" and candidates and all(row["status"] == "NOT_EVALUABLE" for row in candidates):
                main = next((row for row in candidates if row.get("dataset") == chosen), candidates[0])
                item["text"] = "Nessun dataset utilizzabile. " + _short_reason(main["reason"])
            blocked = True
        else:
            warned = key == "dataset" and (warnings or checks.get(chosen, {}).get("status") == "WARNING")
            text = messages.get(key, "")
            if warned:
                text = " · ".join(filter(None, (text, "con avvisi")))
            item = dict(id=key, label=label, status="WARNING" if warned else "PASS", text=text)
        items.append(item)
    decision = dict(status=status, blocked_at=stop, reason=reason if stop else None, steps=items)
    if (outcome["code"] == "PM2" and status == "NOT_EVALUABLE" and stop in {"source", "dataset", "evidence"}
            and not missing_profile_data):
        decision["blocking_reason"] = reason
    return decision


def build(evaluation):
    """Use the engine's source decisions where supplied, with per-source checks for the rest."""
    evidence = evaluation.get("evidence") or {}
    names = dataset_names(evaluation)
    result = {}
    for outcome in evaluation["results"]:
        checks = {name: _dataset_quality(name, evidence.get(name) or {}, evaluation, outcome) for name in names}
        result[outcome["code"]] = {**_steps(outcome, checks, evaluation), "datasets": checks}
    return result


