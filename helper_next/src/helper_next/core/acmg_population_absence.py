"""PM2 covered-absence policy, independent of numerical frequency bounds.

Qualification reuses public caches and optional indexed local reference checks.
It never fetches, writes, fabricates counts or changes a VCEP's numerical rule.
"""
import copy

from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_population_conditions import COMPARISONS
from helper_next.core.acmg_population_coverage import PM2_MIN_DEPTH, PM2_OPTIMAL_DEPTH
from helper_next.core import acmg_population_flags as annotation_flags
from helper_variants import gnomad_frequency as gnomad


VERSION = "helper-covered-absence-v1"
METHOD = "QUALIFIED_ABSENCE_AND_REGIONAL_COVERAGE"
MNV_PROXY_METHOD = "MNV_LOWEST_COMPONENT_AF"
MNV_MAX_AF_RATIO = 2
SOURCE = "https://www.clinicalgenome.org/site/assets/files/6773/vcep_general_standardized_summary_text_v1-1.pdf"
LOCAL_POLICY_SOURCE = "helper:population-local-standard-v1"
LOCAL_POLICY_BASIS = "LOCAL_COVERED_ABSENCE"
FIELDS = ("assembly", "chromosome", "position", "reference", "alternate")
RAW_FIELDS = ("reference_build", "chromosome", "position", "reference", "alternate")
SOURCE_FIELDS = (*RAW_FIELDS, "dataset", "release", "parser_version", "retrieval_status", "availability",
                 "status", "error", "partial", "variant_flags", "datasets", "ac", "an", "af", "ac_hom",
                 "ac_hemi", "flags", "filters", "max_population_af")


def _allele(data):
    return gnomad._allele(*(data.get(key) for key in RAW_FIELDS))


def _snapshot(data):
    region = copy.deepcopy(data.get("region_coverage"))
    if isinstance(region, dict):
        region.pop("retrieved_at", None)
    return digest({**{key: data.get(key) for key in SOURCE_FIELDS},
                   **({"mnv_components": data["mnv_components"]} if "mnv_components" in data else {}),
                   "region_coverage": region})["value"]


def _is_mnv(allele):
    return len(allele[3]) == len(allele[4]) > 1 and allele[3] != allele[4]


def _normalization(identity, allele):
    """A non-SNV lookup needs a bound normalized allele, not just coordinates."""
    if len(allele[3]) == len(allele[4]) == 1:
        return dict(method="SNV_NO_ALIGNMENT_REQUIRED")
    if not _is_mnv(allele) and (min(len(allele[3]), len(allele[4])) != 1 or allele[3][0] != allele[4][0]):
        return None  # Unequal-length complex delins remain outside this local route.
    from helper_variants import liftover
    original = gnomad._identity_allele(identity)
    if original[0] == "GRCh37":
        projection = liftover._cached(liftover.cache_path(), "|".join(map(str, original))) or {}
        try:
            if (projection.get("status") == "mapped" and not projection.get("error")
                    and projection.get("method") == "NCBI Variation Services SPDI"
                    and projection.get("validation", {}).get("status") == "contextual_allele"
                    and projection.get("validation", {}).get("reference_match") is not False
                    and _allele(projection.get("source") or {}) == original
                    and _allele(projection.get("target") or {}) == allele):
                return dict(method="NCBI_CONTEXTUAL_VCF", source=projection.get("source_url"),
                            source_allele=dict(zip(FIELDS, original)), lookup_allele=dict(zip(FIELDS, allele)))
        except (TypeError, ValueError):
            pass
    from helper_next.core.biological_identity import allele_refs
    result = allele_refs(*allele, checksum_reference=False)[0]
    provenance = result.get("reference_provenance") or {}
    resolved = result.get("identity") or {}
    if (result.get("status") == "RESOLVED" and provenance.get("ref_status") == "VERIFIED"
            and provenance.get("normalization") == "REFERENCE_NORMALIZED"
            and all(resolved.get(key) == value for key, value in zip(FIELDS[2:], allele[2:]))):
        return dict(method="REFERENCE_NORMALIZED", reference_status="VERIFIED")
    return None


def _mnv_components(allele, lookup):
    """Bind the source facts for every changed base without assuming phase."""
    components = [(allele[0], allele[1], allele[2] + offset, ref, alt)
                  for offset, (ref, alt) in enumerate(zip(allele[3], allele[4])) if ref != alt]
    sources = list(lookup(components))
    if len(sources) != len(components):
        sources = [None] * len(components)
    checks = []
    for component, source in zip(components, sources):
        label = "chr" + component[1] + ":" + str(component[2]) + " " + component[3] + ">" + component[4]
        check = dict(allele=dict(zip(FIELDS, component)), status="NOT_VERIFIED", source=None)
        reason = "dati non acquisiti; acquisire i dati gnomAD per completare la verifica delle componenti"
        if isinstance(source, dict):
            check["source"] = {key: copy.deepcopy(source.get(key)) for key in SOURCE_FIELDS}
            if not gnomad._matches_context(source, gnomad.cache_key(*component)):
                reason = "identità, release o parser non corrispondenti"
            elif (source.get("availability") != "AVAILABLE" or source.get("error") or source.get("partial")
                  or source.get("retrieval_status") not in ("FOUND", "NOT_FOUND")):
                reason = "ricerca gnomAD incompleta o non disponibile"
            elif source.get("retrieval_status") == "FOUND":
                reason = "componente osservata: frequenza e fase della MNV non determinabili dalle singole SNV"
                check["status"] = "OBSERVED"
            elif (source.get("status") != "not_observed_coverage_unknown"
                  or not annotation_flags.usable(source.get("variant_flags"))
                  or not annotation_flags.usable(source.get("flags", []))
                  or not annotation_flags.filters_usable(source.get("filters", []))
                  or any(source.get(key) is not None for key in ("ac", "an", "af", "ac_hom", "ac_hemi", "max_population_af"))):
                reason = "assenza non verificata: conteggi discordanti o flag di qualità"
            else:
                rows = source.get("datasets")
                for name in ("joint", "exomes", "genomes"):
                    row = rows.get(name) if isinstance(rows, dict) else None
                    if (not isinstance(row, dict) or row.get("presence") != "NOT_OBSERVED" or not annotation_flags.usable(row.get("flags", []))
                            or (row.get("filters") is not None and not annotation_flags.filters_usable(row["filters"]))
                            or row.get("unreliable") is True or row.get("populations") not in (None, [])
                            or any(row.get(key) is not None for key in ("ac", "an", "af", "ac_hom", "ac_hemi"))):
                        reason = "assenza non verificata: osservazioni o qualità discordanti in " + name
                        break
                else:
                    check["status"] = "ABSENT"
                    reason = "ricerca completa: sostituzione componente non osservata"
        check["reason"] = label + ": " + reason
        checks.append(check)
    return checks


def component_warnings(checks, dataset=None):
    warnings = []
    for check in checks:
        source = check.get("source") or {}
        label = check["reason"].split(": ", 1)[0]
        warnings.extend(annotation_flags.warnings(source.get("variant_flags", []), source.get("flags", [])))
        warnings.extend(annotation_flags.filter_warnings(source.get("filters"), label))
        rows = source.get("datasets")
        for name, row in (rows.items() if isinstance(rows, dict) else []):
            if isinstance(row, dict) and (dataset is None or dataset == name):
                warnings.extend(annotation_flags.warnings(row.get("flags", [])))
                warnings.extend(annotation_flags.filter_warnings(row.get("filters"), label + " · " + name))
    return list(dict.fromkeys(warnings))


def _coverage_failure(region):
    """Explain measured coverage without treating unavailable values as zero."""
    from helper_next.core.acmg_population_rules import number
    def display(value):
        return f"{value:.2f}".rstrip("0").rstrip(".").replace(".", ",")
    details = []
    for name, label in (("exomes", "Esomi"), ("genomes", "Genomi")):
        row = (region.get("datasets") or {}).get(name) or {}
        if row.get("available") is not True:
            details.append(label + ": copertura non disponibile")
            continue
        status = {"LOW": "insufficiente", "INCOMPLETE": "incompleta"}.get(
            row.get("status"), "adeguatezza non confermata")
        measures = []
        for key, text in (("mean", "profondità media"), ("mean_min", "minimo delle profondità medie per base")):
            value = row.get(key)
            measures.append(text + (" circa " + display(value) + "×" if number(value) and value >= 0
                                    else " non disponibile"))
        fraction = row.get("over_20_min")
        measures.append("frazione minima di campioni a ≥20× " + (
            "circa " + display(100 * fraction) + "%" if number(fraction) and 0 <= fraction <= 1 else "non disponibile"))
        count = row.get("positions_evaluated")
        size = row.get("positions_expected")
        measures.append("basi valutate " + (f"{count}/{size}" if type(count) is int and type(size) is int
                                            else "non disponibili"))
        details.append(label + ": copertura " + status + ", " + ", ".join(measures))
    return ("Assenza non qualificata: nessun dataset con copertura completa e "
            f"profondità media per base di almeno {PM2_MIN_DEPTH}×. "
            "Variante non osservata in gnomAD; AF, AC e AN non forniti dalla fonte. "
            + "; ".join(details)
            + ". L'assenza del record non dimostra una frequenza pari a zero")


def qualify(data, identity, *, component_lookup=None):
    """Construct source-bound facts for an exact complete v4 NOT_FOUND lookup."""
    if data.get("retrieval_status") != "NOT_FOUND":
        return data
    fact = dict(version=VERSION, status="NOT_QUALIFIED", reason="", datasets={}, normalization=None,
                query_allele=dict(zip(FIELDS, gnomad._identity_allele(identity))),
                snapshot_digest=_snapshot(data))
    def finish(reason, stage="evidence"):
        fact.update(reason=reason, evaluation_stage=stage)
        return {**data, "covered_absence": fact}
    if (data.get("parser_version") != gnomad.PARSER_VERSION or data.get("dataset") != "gnomad_r4"
            or data.get("release") != gnomad.FREQUENCY_RELEASE or data.get("availability") != "AVAILABLE"
            or data.get("status") != "not_observed_coverage_unknown"
            or data.get("error") or data.get("partial") or not annotation_flags.usable(data.get("variant_flags"), allow_regional=True)
            or not annotation_flags.usable(data.get("flags", []), allow_regional=True) or not annotation_flags.filters_usable(data.get("filters", []))
            or any(data.get(key) is not None for key in ("ac", "an", "af", "ac_hom", "ac_hemi", "max_population_af"))):
        return finish("Ricerca gnomAD incompleta, fonte non verificata o flag di qualità", "source")
    try:
        allele = _allele(data)
        if allele[0] != "GRCh38" or max(len(allele[3]), len(allele[4])) > 50:
            raise ValueError("Unsupported covered-absence allele")
        key = gnomad.cache_key(*(identity[key] for key in FIELDS))
        if not gnomad._matches_context(data, key):
            raise ValueError("Allele mismatch")
    except (ValueError, TypeError, KeyError):
        return finish("Identità dell'allele o proiezione non verificata", "source")
    datasets = data.get("datasets") or {}
    for name in ("joint", "exomes", "genomes"):
        row = datasets.get(name) or {}
        if (row.get("presence") != "NOT_OBSERVED" or not annotation_flags.usable(row.get("flags", []), allow_regional=True)
                or (row.get("filters") is not None and not annotation_flags.filters_usable(row.get("filters")))
                or row.get("unreliable") is True
                or row.get("populations") not in (None, [])
                or any(row.get(key) is not None for key in ("ac", "an", "af", "ac_hom", "ac_hemi"))):
            return finish("Assenza non qualificata: osservazioni o dati discordanti in " + name, "dataset")
    regional_problem = annotation_flags.region_problem(data.get("variant_flags"), data.get("flags"),
                                         *(row.get("flags") for row in datasets.values() if isinstance(row, dict)))
    if regional_problem:
        return finish(regional_problem, "dataset")
    fact["normalization"] = _normalization(identity, allele)
    if not fact["normalization"]:
        return finish("Assenza non qualificata: normalizzazione dell'allele non documentata da NCBI o riferimento locale")
    if _is_mnv(allele):
        checks = _mnv_components(allele, component_lookup or gnomad.cached_variants)
        # Never reuse conclusions attached to a previous packet. Bind fresh
        # component source facts to the same immutable absence evidence.
        data = {**data, "mnv_components": checks}
        fact["mnv_components"] = copy.deepcopy(checks)
        fact["snapshot_digest"] = _snapshot(data)
        if not any(check["status"] == "ABSENT" for check in checks):
            return finish("Assenza MNV non qualificata: " + "; ".join(check["reason"] for check in checks))
    region = data.get("region_coverage") or {}
    expected = gnomad._region_coverage_context(allele)
    keys = ("policy_version", "reference_build", "chromosome", "start", "stop", "locus_start", "locus_stop",
            "flank", "maximum_span", "minimum_mean", "minimum_over_20")
    if any(region.get(key) != expected[key] for key in keys):
        return finish("Assenza non qualificata: copertura regionale mancante o riferita a un altro allele/intervallo")
    if expected["stop"] - expected["start"] + 1 > gnomad.REGION_COVERAGE_MAX_SPAN:
        return finish("Assenza non qualificata: intervallo troppo ampio")
    from helper_next.core.acmg_population_rules import number
    coverage_checks = {}
    for name in ("exomes", "genomes"):
        region_row = (region.get("datasets") or {}).get(name) or {}
        locus = region_row.get("locus")
        start, stop = expected["locus_start"], expected["locus_stop"]
        if isinstance(locus, dict):
            row = locus if (locus.get("start"), locus.get("stop")) == (start, stop) else {}
            scope = "LOCUS"
        else:
            # A complete legacy region can prove the minimum depth of the locus.
            site_status = region_row.get("locus_status")
            row = region_row if (site_status == "ADEQUATE"
                                 or site_status == "LOW" and region_row.get("status") == "LOW") else {}
            start, stop = expected["start"], expected["stop"]
            scope = "REGION"
        size = stop - start + 1
        mean, depth, fraction = (row.get(key) for key in ("mean", "mean_min", "over_20_min"))
        coverage_checks[name] = dict(row, scope=scope, start=start, stop=stop, source=region_row.get("source"))
        fraction_advisory = number(fraction) and 0 <= fraction < gnomad.MIN_OVER_20
        depth_advisory = number(depth) and PM2_MIN_DEPTH <= depth < PM2_OPTIMAL_DEPTH
        fraction_bases = row.get("fraction_bases_adequate")
        # A LOW source summary is usable if complete measurements pass the
        # PM2 floor and explain the failure of the source's stricter checks.
        if fraction_advisory or depth_advisory:
            consistent_summary = (row.get("status") == "LOW" and row.get("adequate") is False
                                  and number(fraction_bases) and 0 <= fraction_bases < 1)
        else:
            consistent_summary = (row.get("status") == "ADEQUATE" and row.get("adequate") is True
                                  and number(fraction_bases) and fraction_bases == 1)
        if (consistent_summary and row.get("available") is True
                and type(row.get("positions_evaluated")) is int and row["positions_evaluated"] == size
                and type(row.get("positions_expected")) is int and row["positions_expected"] == size
                and number(mean) and number(depth) and mean >= depth >= PM2_MIN_DEPTH
                and number(fraction) and 0 <= fraction <= 1 and region_row.get("source")):
            fact["datasets"][name] = dict(mean=mean, mean_min=depth, over_20_min=fraction,
                start=start, stop=stop, positions_evaluated=size, scope=scope,
                coverage_release="4.0" if name == "exomes" else "3.0.1", source=region_row["source"])
            if fraction_advisory:
                fact["datasets"][name]["fraction_advisory"] = True
            if depth_advisory:
                fact["datasets"][name]["depth_advisory"] = True
    fact["coverage_checks"] = coverage_checks
    if not fact["datasets"]:
        if any(row.get("scope") == "LOCUS" for row in coverage_checks.values()):
            return finish(_coverage_failure({"datasets": coverage_checks}))
        return finish(_coverage_failure(region))
    fact["status"] = "QUALIFIED"
    return finish("Ricerca completa dell'allele normalizzato e copertura regionale adeguata in " + ", ".join(fact["datasets"]))


def coverage_warning(summary, label):
    profile_requirement = summary.get("profile_coverage_advisory")
    if not (summary.get("depth_advisory") or summary.get("fraction_advisory") or profile_requirement):
        return None
    def display(value):
        return f"{value:.2f}".rstrip("0").rstrip(".").replace(".", ",")
    details = []
    if profile_requirement:
        details.append(f"profondità media minima {display(summary['mean_min'])}× "
                       f"(requisito del profilo {profile_requirement}, si applica la regola locale)")
    if summary.get("depth_advisory"):
        details.append(f"copertura non ottimale · profondità media minima {display(summary['mean_min'])}× "
                       f"(riferimento {PM2_OPTIMAL_DEPTH}×)")
    if summary.get("fraction_advisory"):
        details.append(f"quota minima a ≥20× {display(100 * summary['over_20_min'])}% "
                       f"(riferimento {100 * gnomad.MIN_OVER_20:g}%)")
    return f"COPERTURA gnomAD: {label} · " + " · ".join(details) + ". Avviso non bloccante per PM2."



def _component_frequency(checks, rule, profile, release, result):
    """Use the lowest component AF per comparable dataset as a proxy for PM2."""
    from helper_next.core import acmg_population as population, acmg_population_coverage as coverage

    sources = [coverage.qualify(check["source"]) for check in checks
               if check["source"].get("status") == "observed"
               and isinstance(check["source"].get("datasets"), dict)
               and annotation_flags.usable(check["source"].get("variant_flags"))
               and annotation_flags.usable(check["source"].get("flags", []))]
    base = {key: value for key, value in rule.items() if key != "population_selection"}
    candidates = {}
    problems = []
    for name in ("exomes", "genomes", "joint"):
        if len(sources) != len(checks):
            break
        frequencies = []
        coverage_warnings = []
        for check, source in zip(checks, sources):
            datasets = source["datasets"]
            row = datasets.get(name)
            if not isinstance(row, dict):
                break
            outcome = population._evaluate_rule("PM2", base, row, datasets if name == "joint" else {},
                                                 profile, release, dataset=name)
            if outcome["status"] not in {"MET", "NOT_MET"} or outcome["value"] is None or not outcome["ac"]:
                break
            if outcome["dataset"] != name:  # A Joint estimate must use Joint for every component.
                break
            frequencies.append(dict(allele=check["allele"], af=outcome["value"], ac=outcome["ac"], an=outcome["an"]))
            allele_label = check["reason"].split(": ", 1)[0]
            coverage_warnings.extend(f"{message} ({allele_label})" for message in outcome.get("warnings", []))
        if len(frequencies) != len(checks):
            continue
        minimum = min(frequencies, key=lambda item: item["af"])
        maximum = max(item["af"] for item in frequencies)
        candidates[name] = dict(components=frequencies, minimum=minimum, maximum_af=maximum)
        if coverage_warnings:
            result.setdefault("warnings", []).extend(coverage_warnings)
        if maximum > minimum["af"] * MNV_MAX_AF_RATIO:
            problems.append(name)

    result.update(route="MNV_COMPONENT_AF", metric="AF_COMPONENT_PROXY", threshold=rule["threshold"],
                  operator=rule["operator"], minimum_an=rule["minimum_an"],
                  calculation=dict(method=MNV_PROXY_METHOD, max_af_ratio=MNV_MAX_AF_RATIO,
                                   component_frequencies=candidates, denominator_inferred=False))
    result.setdefault("warnings", []).append(
        "MNV gnomAD: le frequenze delle componenti sono usate come stima indiretta; fase e frequenza dell'MNV non misurate.")
    if not candidates:
        result["reason"] = "PM2 non valutabile: nessun dataset con frequenze utilizzabili per tutte le componenti della MNV"
        return result
    if problems:
        result["reason"] = (f"PM2 non valutabile: le AF delle componenti differiscono di oltre {MNV_MAX_AF_RATIO} volte in "
                            + ", ".join(problems))
        return result

    dataset, selected = max(candidates.items(), key=lambda item: item[1]["minimum"]["af"])
    value = selected["minimum"]["af"]
    result.update(dataset=dataset, value=value)
    result["calculation"]["selected_component"] = selected["minimum"]
    result["calculation"]["selected_dataset"] = dataset
    comparison = f"AF minima delle componenti {value:.8g} ({dataset}); soglia PM2 {rule['operator']} {rule['threshold']:.8g}"
    if population.COMPARISONS[rule["operator"]](value, rule["threshold"]):
        result.update(status="MET", reason="PM2_Supporting con frequenza indiretta: " + comparison)
    else:
        result["reason"] = "PM2 non valutabile con la stima indiretta oltre soglia: " + comparison
    return result


def supports_rule(rule):
    """An all-cohort absence lookup cannot supply specialty cohorts or gene coverage."""
    return (rule.get("coverage_scope") != "gene"
            and not any(rule.get(key) for key in ("dataset_by_release", "required_subset", "paired_absence_sources",
                                                  "requires_sex_specific", "minimum_exome_coverage", "minimum_joint_ac")))


def evaluate(identity, data, *, profile=None, rule=None):
    """Evaluate the authorized absence route and the two local MNV inferences."""
    fact = data.get("covered_absence") or {}
    result = dict(code="PM2", status="NOT_EVALUABLE", strength="SUPPORTING", metric="COVERED_ABSENCE",
                  route="COVERED_ABSENCE", value=None, population=None, ac=None, an=None,
                  threshold=None, operator=None, minimum_an=None, dataset="joint", evaluation_stage="evidence",
                  reason="Variante non osservata e AN non disponibile: qualificazione dell'assenza non ancora disponibile")
    if (fact.get("version") != VERSION or fact.get("query_allele") != dict(zip(FIELDS, gnomad._identity_allele(identity)))
            or fact.get("snapshot_digest") != _snapshot(data)):
        return result
    result["reason"] = fact.get("reason") or result["reason"]
    result["evaluation_stage"] = fact.get("evaluation_stage", "evidence")
    checks = fact.get("mnv_components") or []
    absent = [check for check in checks if check["status"] == "ABSENT"]
    local = (profile or {}).get("policy_type") in {"LOCAL_STANDARD", "LOCAL_OVERRIDE"}
    if checks:
        warnings = component_warnings(checks)
        if warnings:
            result["warnings"] = warnings
        if not local and len(absent) != len(checks):
            result.update(reason="Assenza MNV non qualificata: " + "; ".join(
                check["reason"] for check in checks if check["status"] != "ABSENT"), evaluation_stage="evidence")
            return result
        if (local and rule and rule.get("population_selection") == "HIGHEST_DATASET_TOTAL_AF"
                and set(rule) <= {"population_selection", "metric", "threshold", "operator", "minimum_an", "strength",
                                  "covered_absence_policy"}
                and fact.get("normalization") and all(check["status"] == "OBSERVED" for check in checks)):
            return _component_frequency(checks, rule, profile, data["release"], result)
    qualified = fact.get("datasets") or {}
    coverage_requirement = None
    local_fallback = bool(rule and not rule.get("covered_absence_policy"))
    if rule and "minimum_coverage" in rule and (qualified or fact.get("coverage_checks")):
        minimum, operator = rule["minimum_coverage"], rule.get("coverage_operator", ">=")
        compare = COMPARISONS[operator]
        coverage_requirement = f"{operator} {minimum:g}×"
        passing = {name: summary for name, summary in qualified.items() if compare(summary["mean_min"], minimum)}
        if passing:
            qualified = passing
        elif qualified:
            local_fallback = True
            qualified = {name: {**summary, "profile_coverage_advisory": coverage_requirement}
                         for name, summary in qualified.items()}
        else:
            result["reason"] += f". Il profilo richiede profondità {coverage_requirement}."
            return result
    if fact.get("status") != "QUALIFIED" or not fact.get("normalization") or not qualified:
        return result
    exact_absence = len(absent) == len(checks)
    if (exact_absence and rule and rule["metric"] in {"AF", "AF_GLOBAL", "AC"}
            and not COMPARISONS[rule["operator"]](0, rule["threshold"])):
        result.update(status="NOT_MET", reason="La soglia del profilo esclude il valore 0 per " + rule["metric"])
        return result
    names = list(qualified)
    fraction_advisories = []
    for name, label in (("exomes", "Esomi"), ("genomes", "Genomi")):
        summary = qualified.get(name, {})
        warning = coverage_warning(summary, label)
        if warning:
            result.setdefault("warnings", []).append(warning)
            if summary.get("fraction_advisory"):
                fraction_advisories.append(name)
    missing = {"exomes": "Esomi", "genomes": "Genomi"}
    for name in names:
        missing.pop(name, None)
    for name, label in missing.items():
        check = fact.get("coverage_checks", {}).get(name, {})
        message = "copertura insufficiente o incompleta" if check.get("available") else "copertura utile al sito non documentata"
        if coverage_requirement and name in fact["datasets"]:
            depth = fact["datasets"][name]["mean_min"]
            message = f"minimo delle profondità medie per base {depth:.2f}× (requisito {coverage_requirement})"
        result.setdefault("warnings", []).append("COPERTURA gnomAD: " + label + " · " + message)
    result.update(status="MET", dataset=names[0] if len(names) == 1 else "joint",
                  reason="PM2_Supporting per assenza verificata dell'allele e copertura regionale adeguata in " + ", ".join(names)
                         + "; AF e AN non forniti dalla fonte, nessun limite di frequenza calcolato",
                  calculation=dict(method=METHOD, version=VERSION, source=profile["source"] if coverage_requirement else SOURCE,
                                   denominator_inferred=False, normalization=copy.deepcopy(fact["normalization"]),
                                   datasets=copy.deepcopy(qualified)))
    if exact_absence:
        result["calculation"]["comparison_af"] = 0
        result["reason"] += "; AF operativa pari a 0 per PM2"
    if local_fallback:
        result["calculation"].update(policy_basis=LOCAL_POLICY_BASIS, source=LOCAL_POLICY_SOURCE)
        result.setdefault("warnings", []).append(
            "PM2 per assenza verificata secondo la regola locale HELPER. Verificare i requisiti del profilo selezionato.")
    if coverage_requirement:
        result["calculation"]["coverage_requirement"] = dict(minimum_mean=minimum, operator=operator)
    if fraction_advisories:
        result["calculation"]["coverage_fraction_advisory_datasets"] = fraction_advisories
    if checks:
        result["calculation"]["mnv_components"] = copy.deepcopy(checks)
        if local:
            message = "MNV gnomAD: assenza inferita da " + ", ".join(check["reason"].split(": ", 1)[0] for check in absent)
            result.setdefault("warnings", []).append(message + ". La fonte può rappresentare le sostituzioni in modo diverso.")
            result["calculation"]["component_inference"] = "ABSENT_COMPONENT"
            result["reason"] = "PM2_Supporting per assenza inferita dalle componenti e copertura adeguata in " + ", ".join(names)
            result["reason"] += f"; {len(absent)} sostituzioni componenti non osservate su {len(checks)}. AF e AN non forniti dalla fonte"
        else:
            result["reason"] += "; verificate assenti anche tutte le " + str(len(checks)) + " sostituzioni componenti della MNV"
    return result
