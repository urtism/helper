"""Versioned VCEP, configurable local defaults and gene/phenotype overrides.

The optional registry is deliberately separate from experimental Priority scores.
VCEP/local profiles require exact gene/disease/inheritance matches. Explicit
saved overrides precede VCEP profiles, which precede the local standard. General
BA1 is only added outside catalogued VCEP genes and known exception genes.
"""
import copy
import json
import math
import os
import re
from functools import lru_cache
from pathlib import Path
import threading

from helper_next.core.acmg_digest import digest
from helper_next.core import acmg_population_preferences as preferences


MODES = {"AUTOSOMAL_DOMINANT", "AUTOSOMAL_RECESSIVE", "SEMIDOMINANT", "X_LINKED",
         "X_LINKED_DOMINANT", "X_LINKED_RECESSIVE"}
CODES = ("BA1", "BS1", "PM2")
LYNCH_ABSENCE = {"GN115", "GN137", "GN138", "GN139"}
_registry_lock = threading.Lock()
RESOURCES = Path(__file__).parent / "resources"
_BUNDLED_FILES = ("acmg_population_vcep_catalog.json", "acmg_population_vcep_profiles.json", "acmg_population_general.json", "acmg_population_local_standard.json", "acmg_population_lynch.json")


def _file_revision(filename):
    stat = filename.stat()
    return (str(filename), stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def revision():
    """Cheap view invalidation; clinical selection still validates the registry."""
    configured = os.environ.get("HELPER_ACMG_POPULATION_RULES", "").strip()
    if not configured:
        return tuple(_file_revision(RESOURCES / name) for name in _BUNDLED_FILES) + (preferences.revision(),)
    filename = Path(configured).expanduser().resolve()
    try:
        return _file_revision(filename)
    except OSError:
        return (str(filename), "UNAVAILABLE")


def number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def validate(profile, *, _depth=0):
    """Reject an incomplete/ambiguous profile rather than guessing defaults."""
    if not isinstance(profile, dict):
        raise ValueError("Profilo delle frequenze non valido")
    if _depth > 2:
        raise ValueError("Troppi livelli di vie alternative")
    for key in ("id", "gene", "disease", "inheritance", "source", "version"):
        if not isinstance(profile.get(key), str) or not profile[key].strip():
            raise ValueError("Profilo delle frequenze: manca " + key)
    if profile.get("validated") is not True or profile["inheritance"] not in MODES:
        raise ValueError("Profilo delle frequenze non validato o ereditarietà non supportata")
    if not profile["gene"].startswith("HGNC:") or ":" not in profile["disease"]:
        raise ValueError("Il profilo richiede identificativi stabili di gene e malattia")
    releases = profile.get("gnomad_releases")
    if not isinstance(releases, list) or not releases or any(not isinstance(item, str) or not item for item in releases):
        raise ValueError("Specificare le release gnomAD verificate per il profilo")
    rules = profile.get("criteria")
    if not isinstance(rules, dict) or not rules or set(rules) - set(CODES):
        raise ValueError("Criteri del profilo delle frequenze non validi")
    for code, rule in rules.items():
        if not isinstance(rule, dict):
            raise ValueError("Regola delle frequenze non valida: " + code)
        threshold = rule.get("threshold")
        is_count = rule.get("metric") in {"AC", "GENOTYPES"}
        if not ((type(threshold) is int and threshold >= 0) if is_count else (number(threshold) and 0 < threshold < 1)):
            raise ValueError("Soglia delle frequenze non valida: " + code)
        expected = {"<", "<="} if code == "PM2" else {">", ">="}
        metrics = {"AF", "FAF95", "AF_UPPER95", "AF_GLOBAL", "AC"} if code == "PM2" else {"FAF95", "AF_LOWER_CI", "AF_POPMAX", "GENOTYPES"}
        if rule.get("operator") not in expected or rule.get("metric") not in metrics:
            raise ValueError("Metrica o confronto non supportati: " + code)
        if type(rule.get("minimum_an")) is not int or rule["minimum_an"] < 1:
            raise ValueError("Specificare il minimo AN: " + code)
        strengths = {"STAND_ALONE"} if code == "BA1" else {"SUPPORTING"} if code == "PM2" else {"STRONG", "SUPPORTING"}
        if rule.get("strength") not in strengths:
            raise ValueError("Strength delle frequenze non supportata: " + code)
        if (rule.get("population_selection") == "HIGHEST_DATASET_TOTAL_AF"
                and (code != "PM2" or rule["metric"] != "AF_GLOBAL"
                     or rule.get("dataset_by_release") or rule.get("requires_sex_specific")
                     or rule.get("population_constraint") or rule.get("paired_absence_sources"))):
            raise ValueError("La policy locale della massima AF totale richiede PM2 AF_GLOBAL senza vincoli di dataset/sesso")
        if "covered_absence_policy" in rule:
            from helper_next.core.acmg_population_absence import VERSION as absence_policy
            from helper_next.core.acmg_population_coverage import pm2_default
            params = profile.get("parameters") or {}
            lynch = (profile.get("policy_type") == "VCEP" and profile["version"] == "2.0"
                     and params.get("cspec_id") in LYNCH_ABSENCE
                     and params.get("source_basis") == "PUBLISHED_VERSION_HTML")
            atm = (profile.get("policy_type") == "VCEP" and profile["gene"] == "HGNC:795"
                   and profile["version"] == "1.6" and params.get("cspec_id") == "GN020"
                   and rule.get("minimum_coverage") == 30 and rule.get("coverage_operator") == ">"
                   and rule.get("coverage_scope", "site") == "site"
                   and not {"minimum_exome_coverage", "paired_absence_sources"}.intersection(rule))
            if (code != "PM2" or rule["covered_absence_policy"] != absence_policy
                    or not (atm or pm2_default(rule) and
                            (lynch or profile.get("policy_type") in {"LOCAL_STANDARD", "LOCAL_OVERRIDE"}))
                    or rule.get("required_subset") or rule.get("requires_sex_specific") or rule.get("dataset_by_release")):
                raise ValueError("Percorso di assenza verificata non valido per questa regola")
        if code == "BA1" and rule.get("exceptions_reviewed") is not True:
            raise ValueError("BA1 richiede la verifica documentata delle eccezioni")
        if (code == "PM2" and rule["metric"] in {"AF", "AF_UPPER95"}) or rule["metric"] in {"AF_LOWER_CI", "AF_POPMAX"}:
            populations = rule.get("populations")
            if (not isinstance(populations, list) or not populations
                    or any(not isinstance(item, str) or not item for item in populations)
                    or len(set(populations)) != len(populations)):
                raise ValueError("PM2 richiede le popolazioni da valutare")
        if rule["metric"] == "AF_UPPER95":
            if (rule.get("confidence") not in {.95, .975} or isinstance(rule["confidence"], bool)
                    or rule.get("confidence") == .975 and rule.get("confidence_label") != "limite superiore dell’intervallo bilaterale 95%"
                    or rule.get("confidence_method") != "CLOPPER_PEARSON_ONE_SIDED"
                    or rule.get("population_selection") != "HIGHEST_OBSERVED_AF"):
                raise ValueError("Definire metodo, confidenza e selezione della popolazione per AF_UPPER95")
            excluded = rule.get("excluded_populations_require_absence")
            if (not isinstance(excluded, list) or not excluded
                    or any(not isinstance(item, str) or not item for item in excluded)
                    or len(excluded) != len(set(excluded)) or set(excluded) & set(rule["populations"])):
                raise ValueError("Popolazioni da verificare per assenza non valide")
            aliases = rule.get("population_aliases", {})
            if (not isinstance(aliases, dict) or any(not isinstance(key, str) or not key
                    or not isinstance(value, str) or not value for key, value in aliases.items())
                    or set(aliases) & (set(excluded) | set(rule["populations"]))
                    or set(aliases.values()) - (set(excluded) | set(rule["populations"]))):
                raise ValueError("Alias delle popolazioni non validi")
            optional = rule.get("optional_absence_populations", [])
            if (not isinstance(optional, list) or any(not isinstance(item, str) or not item for item in optional)
                    or len(optional) != len(set(optional)) or set(optional) & (set(excluded) | set(rule["populations"]))):
                raise ValueError("Popolazioni opzionali non valide")
            routes = rule.get("count_routes", [])
            if (not isinstance(routes, list) or any(not isinstance(item, dict)
                    or type(item.get("maximum_ac")) is not int or item["maximum_ac"] < 1
                    or type(item.get("minimum_an")) is not int or item["minimum_an"] < 1 for item in routes)):
                raise ValueError("Vie alternative AC/AN non valide")
        for key in ("maximum_homozygotes", "maximum_hemizygotes", "maximum_homo_hemizygotes", "maximum_ac", "minimum_joint_ac", "minimum_homozygotes", "maximum_population_ac"):
            if key in rule and (type(rule[key]) is not int or rule[key] < 0):
                raise ValueError("Limite di genotipi non valido: " + key)
        if "minimum_ac" in rule and (type(rule["minimum_ac"]) is not int or rule["minimum_ac"] < 1
                                     or rule["metric"] not in {"FAF95", "AF_LOWER_CI", "AF_POPMAX"}):
            raise ValueError("Minimo AC non valido o metrica non supportata")
        if "maximum_threshold" in rule:
            if (rule["metric"] == "AF_UPPER95" or not number(rule["maximum_threshold"]) or not threshold < rule["maximum_threshold"] < 1
                    or rule.get("maximum_operator") not in {"<", "<="}):
                raise ValueError("Limite superiore della frequenza non valido")
        if "requires_sex_specific" in rule and type(rule["requires_sex_specific"]) is not bool:
            raise ValueError("Richiesta dei dati per sesso non valida")
        if "sex" in rule and (rule["sex"] not in {"XX", "XY"} or not rule.get("requires_sex_specific")
                              or not profile["inheritance"].startswith("X_LINKED")):
            raise ValueError("Strato per sesso della specifica non valido")
        if "requires_founder_exclusion" in rule and (code == "PM2" or type(rule["requires_founder_exclusion"]) is not bool):
            raise ValueError("Verifica delle varianti fondatrici non valida")
        if "check_all_populations" in rule and (type(rule["check_all_populations"]) is not bool
                or rule["check_all_populations"] and (code != "PM2" or rule["metric"] != "AF")):
            raise ValueError("Verifica delle frequenze di tutte le popolazioni non valida")
        if rule["metric"] == "AF_LOWER_CI" and (not number(rule.get("confidence")) or not .95 <= rule["confidence"] < 1):
            raise ValueError("Confidenza del limite inferiore non valida")
        if rule["metric"] == "GENOTYPES" and (not isinstance(rule.get("count_keys"), list)
                or not rule["count_keys"] or len(rule["count_keys"]) != len(set(rule["count_keys"]))
                or set(rule["count_keys"]) - {"ac_hom", "ac_hemi"}):
            raise ValueError("Conteggi di genotipo non validi")
        for key in ("minimum_coverage", "minimum_exome_coverage"):
            if key in rule and (not number(rule[key]) or rule[key] <= 0):
                raise ValueError("Requisito di copertura non valido")
        if "coverage_scope" in rule and rule["coverage_scope"] not in {"site", "gene"}:
            raise ValueError("Ambito della copertura non valido")
        if "coverage_operator" in rule and rule["coverage_operator"] not in {">", ">="}:
            raise ValueError("Confronto della copertura non valido")
        if "missing_faf_metric" in rule and (rule["metric"] != "FAF95"
                or rule["missing_faf_metric"] not in ({"AF"} if code == "PM2" else {"AF_POPMAX"})
                or not isinstance(rule.get("missing_faf_populations"), list) or not rule["missing_faf_populations"]):
            raise ValueError("Fallback esplicito della specifica non valido")
        if "requires_source_review" in rule and type(rule["requires_source_review"]) is not bool:
            raise ValueError("Revisione della specifica non valida")
        if "required_subset" in rule and rule["required_subset"] not in {"non_cancer"}:
            raise ValueError("Subset della specifica non valido")
        if "paired_absence_sources" in rule and (code != "PM2" or rule["metric"] != "AC" or rule["threshold"] != 0
                or rule.get("operator") != "<=" or rule.get("required_subset") != "non_cancer"
                or rule.get("minimum_coverage") != 25 or rule.get("requires_source_review") is not True
                or rule["paired_absence_sources"] != ["v2_1_1_exomes", "v3_1_2_genomes"]):
            raise ValueError("La regola di assenza BRCA richiede entrambi i dataset storici e soglia zero")
        if "dataset_by_release" in rule and (not isinstance(rule["dataset_by_release"], dict)
                or set(rule["dataset_by_release"]) != set(releases)
                or any(value not in {"exomes", "genomes"} for value in rule["dataset_by_release"].values())):
            raise ValueError("Dataset della specifica non valido")
        if "not_with_benign_classification" in rule and (code != "PM2" or type(rule["not_with_benign_classification"]) is not bool):
            raise ValueError("Condizione sulla classificazione benigna non valida")
        if "not_with_criteria" in rule and (not isinstance(rule["not_with_criteria"], list)
                or set(rule["not_with_criteria"]) - {"PS4", "BS2"}):
            raise ValueError("Criteri incompatibili non validi")
        if "upper_ci_minimum_ac" in rule and (rule["metric"] != "AF_UPPER95" or type(rule["upper_ci_minimum_ac"]) is not int or rule["upper_ci_minimum_ac"] < 1):
            raise ValueError("Conteggio minimo per il limite superiore non valido")
        if "faf_populations" in rule and (not isinstance(rule["faf_populations"], list) or not rule["faf_populations"]
                or set(rule["faf_populations"]) - {"afr", "amr", "eas", "mid", "nfe", "sas"}):
            raise ValueError("Popolazioni FAF della specifica non valide")
        if "population_constraint" in rule:
            constraint = rule["population_constraint"]
            if (rule["metric"] != "AF_GLOBAL" or not isinstance(constraint, dict)
                    or not number(constraint.get("threshold")) or not 0 < constraint["threshold"] < 1
                    or constraint.get("operator") not in {"<", "<="}
                    or type(constraint.get("minimum_ac")) is not int or constraint["minimum_ac"] < 1
                    or not isinstance(constraint.get("populations"), list) or not constraint["populations"]):
                raise ValueError("Condizione sulle frequenze di ascendenza non valida")
        if "alternatives" in rule:
            alternatives = rule["alternatives"]
            if not isinstance(alternatives, list) or not 1 <= len(alternatives) <= 8 or any(not isinstance(item, dict) for item in alternatives):
                raise ValueError("Vie alternative non valide")
            base = {key: value for key, value in rule.items() if key != "alternatives"}
            for route in alternatives:
                validate({**profile, "criteria": {code: {**base, **route}}}, _depth=_depth + 1)
    # A grey zone is required; BS1 is not simply the complement of PM2.
    pm2, bs1, ba1 = (rules.get(code) for code in ("PM2", "BS1", "BA1"))
    if pm2 and bs1 and pm2["metric"] != "AC" and pm2["threshold"] >= bs1["threshold"]:
        raise ValueError("Le soglie PM2 e BS1 devono lasciare un intervallo senza criteri")
    if bs1 and ba1 and bs1["threshold"] >= ba1["threshold"]:
        raise ValueError("La soglia BA1 deve superare la soglia BS1")
    if any(rule.get("requires_founder_exclusion") or rule.get("requires_source_review") for rule in rules.values()):
        source_digest = profile.get("parameters", {}).get("source_digest")
        if not isinstance(source_digest, str) or not source_digest:
            raise ValueError("La verifica delle varianti fondatrici richiede l'identificativo della specifica sorgente")
    unavailable = profile.get("unavailable_criteria", {})
    if (not isinstance(unavailable, dict) or set(unavailable) - set(CODES)
            or any(not isinstance(reason, str) or not reason.strip() for reason in unavailable.values())):
        raise ValueError("Motivi dei criteri non automatizzati non validi")
    exclusions = profile.get("excluded_alleles", [])
    if not isinstance(exclusions, list) or any(not isinstance(item, str) for item in exclusions):
        raise ValueError("Elenco delle eccezioni non valido")
    digest(profile)  # Also rejects non-finite epidemiological parameters.
    return copy.deepcopy(profile)


@lru_cache(maxsize=4)
def _registry(filename, stamp):
    data = json.loads(Path(filename).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("schema_version") != 1 or not isinstance(data.get("profiles"), list):
        raise ValueError("Registro delle frequenze non valido")
    index = {}
    for value in data["profiles"]:
        item = validate(value)
        key = (item["gene"], item["disease"], item["inheritance"])
        if key in index:
            raise ValueError("Più profili delle frequenze per lo stesso contesto: risolvere l'ambiguità")
        index[key] = item
    return index


@lru_cache(maxsize=2)
def _bundled(stamp):
    catalog = json.loads((RESOURCES / _BUNDLED_FILES[0]).read_text(encoding="utf-8"))
    profiles = json.loads((RESOURCES / _BUNDLED_FILES[1]).read_text(encoding="utf-8"))
    general = json.loads((RESOURCES / _BUNDLED_FILES[2]).read_text(encoding="utf-8"))
    lynch = json.loads((RESOURCES / _BUNDLED_FILES[4]).read_text(encoding="utf-8"))
    if (catalog.get("schema_version") != 1 or profiles.get("schema_version") != 1
            or general.get("schema_version") != 1 or profiles.get("catalog_digest") != digest(catalog)["value"]):
        raise ValueError("Catalogo VCEP/profili non coerenti: ripetere l'importazione verificata")
    if lynch.get("schema_version") != 1 or lynch.get("sources_digest") != digest(lynch["sources"])["value"]:
        raise ValueError("Fonti pubblicate Lynch non coerenti")
    lynch_sources = {s["id"]: s for s in lynch["sources"]}
    for profile in lynch["profiles"]:
        source = lynch_sources[profile["parameters"]["cspec_id"]]
        if (profile["parameters"]["source_digest"] != source["population_digest"]
                or digest({k: v for k, v in source.items() if k != "population_digest"})["value"] != source["population_digest"]):
            raise ValueError("Profilo Lynch non corrispondente alla fonte pubblicata")
        if (profile.get("criteria", {}).get("PM2", {}).get("covered_absence_policy")
                and not source["excerpts"]["PM2"].startswith("Absent/")):
            raise ValueError("Via di assenza Lynch non documentata nella specifica pubblicata")
    index, by_gene = {}, {}
    for value in profiles["profiles"] + lynch["profiles"]:
        item = validate(value)
        key = (item["gene"], item["disease"], item["inheritance"])
        if key in index:
            raise ValueError("Profili VCEP ambigui")
        index[key] = item
    for entry in catalog["entries"]:
        for context in entry["contexts"]:
            if context.get("gene"):
                by_gene.setdefault(context["gene"], []).append((entry, context))
    return index, by_gene, general


def _base_selection(identity):
    with _registry_lock:
        index, by_gene, general = _bundled(tuple(_file_revision(RESOURCES / name) for name in _BUNDLED_FILES))
    modes = identity.get("inheritance", [])
    gene, disease = identity.get("gene"), identity.get("disease")
    exact = index.get((gene, disease, modes[0])) if len(modes) == 1 else None
    known = by_gene.get(gene, [])
    coverage = dict(status="VCEP_PROFILE" if exact else "NO_PROFILE", sources=[
        dict(id=e["id"], version=e["version"], source=e["source"], released=e["released"],
             population_digest=e["population_digest"], disease=c["disease"], inheritance=c["inheritance"])
        for e, c in known], unavailable_criteria={})
    if exact:
        if exact.get("parameters", {}).get("source_basis") == "PUBLISHED_VERSION_HTML":
            coverage["sources"] = [dict(id=exact["parameters"]["cspec_id"], version=exact["version"], source=exact["source"],
                released=True, source_basis="PUBLISHED_VERSION_HTML", population_digest=exact["parameters"]["source_digest"],
                disease=exact["disease"], inheritance=[exact["inheritance"]])]
        coverage["unavailable_criteria"] = exact.get("unavailable_criteria", {})
        return copy.deepcopy(exact), coverage
    if not editable_context(identity):
        coverage["reason"] = "Servono identificativi stabili di gene/malattia ed ereditarietà unica"
        return None, coverage
    mapped_context = any((gene, disease, mode) in index for mode in MODES)
    if any(entry["released"] and context.get("disease") == disease
           and (modes[0] in context.get("inheritance", [])
                or (not context.get("inheritance") and not mapped_context))
           for entry, context in known):
        coverage.update(status="VCEP_NOT_IMPLEMENTED",
                        reason="VCEP pubblicato per il contesto, regola automatica non disponibile")
        return None, coverage
    profile = standard(identity)
    if gene in general["excluded_genes"]:
        profile["criteria"].pop("BS1")
        profile["unavailable_criteria"] = dict(
            BA1="Gene con eccezioni note: BA1 generale escluso.",
            BS1="Gene con eccezioni note alle regole di frequenza benigne: salvare una soglia locale verificata per questa coppia gene–fenotipo.")
    if known:
        profile.setdefault("unavailable_criteria", {})["BA1"] = "Gene con specifica VCEP importata: BA1 generale escluso per questo contesto."
        coverage.update(status="LOCAL_STANDARD", reason="Standard locale configurabile; specifica VCEP importata ma non eseguibile per questo contesto.")
        return profile, coverage
    if gene in general["excluded_genes"]:
        coverage.update(status="GENERAL_BA1_EXCEPTION", reason=(
            "Gene con alleli nella lista delle eccezioni BA1 ClinGen: revisione richiesta; BA1 generale non automatico."))
        return profile, coverage
    profile["criteria"].update(copy.deepcopy(general["profile"]["criteria"]))
    profile["parameters"]["general_ba1_source"] = general["profile"]["source"]
    profile = validate(profile)
    coverage.update(status="LOCAL_STANDARD", unavailable_criteria={})
    return profile, coverage


def editable_context(identity):
    modes = identity.get("inheritance", [])
    return (len(modes) == 1 and modes[0] in MODES
            and isinstance(identity.get("gene"), str) and bool(re.fullmatch(r"HGNC:\d+", identity["gene"]))
            and isinstance(identity.get("disease"), str) and bool(re.fullmatch(r"(?:MONDO|ORPHA|HP|OMIM):\d+", identity["disease"])))


@lru_cache(maxsize=2)
def _standard(stamp):
    data = json.loads((RESOURCES / _BUNDLED_FILES[3]).read_text())
    if data.get("schema_version") != 1:
        raise ValueError("Standard locale delle frequenze non valido")
    return data["profile"]


def standard(identity):
    if not editable_context(identity):
        raise ValueError("Seleziona una coppia gene–fenotipo con ereditarietà supportata")
    result = copy.deepcopy(_standard(_file_revision(RESOURCES / _BUNDLED_FILES[3])))
    result.update(gene=identity["gene"], disease=identity["disease"], inheritance=identity["inheritance"][0])
    return validate(result)


def _default_selection(identity):
    base, coverage = _base_selection(identity)
    if (base or {}).get("policy_type") == "VCEP" or coverage["status"] == "VCEP_NOT_IMPLEMENTED":
        return base, coverage
    if editable_context(identity):
        saved = preferences.latest(identity)
        if saved and saved["profile"] is not None:
            chosen = validate(saved["profile"])
            current_pm2 = (base or {}).get("criteria", {}).get("PM2", {})
            if (current_pm2.get("population_selection") == "HIGHEST_DATASET_TOTAL_AF"
                    and chosen.get("parameters", {}).get("local_override", {}).get("base_source") == base["source"]
                    and "PM2" in chosen["criteria"]
                    and chosen["criteria"]["PM2"].get("population_selection") != "HIGHEST_DATASET_TOTAL_AF"):
                threshold = chosen["criteria"]["PM2"]["threshold"]
                chosen["criteria"]["PM2"] = {**copy.deepcopy(current_pm2), "threshold": threshold}
                chosen["parameters"]["pm2_population_policy"] = base["parameters"]["pm2_population_policy"]
                chosen = validate(chosen)
            # Upgrade the policy of older standard-derived overrides in memory;
            # preserve their thresholds and immutable stored revision history.
            pm2 = chosen.get("criteria", {}).get("PM2")
            if (current_pm2.get("covered_absence_policy") and pm2 is not None
                    and chosen.get("parameters", {}).get("local_override", {}).get("base_source") == "helper:population-local-standard-v1"):
                if "covered_absence_policy" not in pm2:
                    pm2["covered_absence_policy"] = current_pm2["covered_absence_policy"]
                    chosen = validate(chosen)
                chosen["parameters"]["covered_absence_policy"] = base["parameters"]["covered_absence_policy"]
            if (chosen["gene"], chosen["disease"], [chosen["inheritance"]]) != (identity["gene"], identity["disease"], identity["inheritance"]):
                raise ValueError("Profilo locale non coerente con il contesto")
            coverage.update(status="LOCAL_OVERRIDE", reason="Soglie personalizzate salvate per questo contesto.", unavailable_criteria=chosen.get("unavailable_criteria", {}))
            return chosen, coverage
    return base, coverage


def threshold_settings(identity, profile):
    if (profile or {}).get("policy_type") == "VCEP" or profile is None and coverage(identity)["status"] == "VCEP_NOT_IMPLEMENTED":
        return dict(enabled=False, reason="Si applica la specifica VCEP pubblicata per questo contesto.")
    enabled = editable_context(identity) and not os.environ.get("HELPER_ACMG_POPULATION_RULES", "").strip()
    if not enabled:
        return dict(enabled=False, reason="Soglie gestite dal registro esterno o contesto non supportato")
    saved = preferences.latest(identity)
    defaults = standard(identity)
    return dict(enabled=True, context_key=preferences.context_key(identity), gene=identity["gene"], disease=identity["disease"],
        inheritance=identity["inheritance"][0], revision=(saved or {}).get("revision", 0),
        has_override=bool(saved and saved["profile"] is not None), profile_digest=digest(profile)["value"],
        unavailable_codes=[code for code in ("BS1", "PM2") if code not in (profile or {}).get("criteria", {})],
        criteria={code: copy.deepcopy((profile or {}).get("criteria", {}).get(code) or defaults["criteria"][code]) for code in ("BS1", "PM2")})


def save_thresholds(identity, thresholds, *, expected_revision, profile_digest, reset=False):
    profile = select(identity)
    settings = threshold_settings(identity, profile)
    if not settings["enabled"]:
        raise ValueError(settings["reason"])
    if settings["profile_digest"] != profile_digest:
        raise preferences.PreferenceConflict("Profilo aggiornato: ricarica le soglie prima di salvarle")
    if reset:
        return preferences.save(identity, None, expected_revision)
    if not isinstance(thresholds, dict) or set(thresholds) != {"BS1", "PM2"}:
        raise ValueError("Specificare le soglie BS1 e PM2")
    chosen = copy.deepcopy(profile or standard(identity))
    if chosen.get("policy_type") != "LOCAL_OVERRIDE":
        chosen.setdefault("parameters", {})["local_override"] = dict(base_source=chosen["source"], base_version=chosen["version"], base_profile_digest=digest(chosen)["value"])
    defaults = standard(identity)
    enabled_codes = [code for code in thresholds if code not in chosen["criteria"]]
    for code, value in thresholds.items():
        count_rule = chosen["criteria"].get(code, {}).get("metric") == "AC"
        if not ((type(value) is int and value >= 0) if count_rule else (number(value) and 0 < value < 1)):
            raise ValueError("Soglia " + code + " non valida: usare una frazione tra 0 e 1")
        rule = chosen["criteria"].setdefault(code, copy.deepcopy(defaults["criteria"][code]))
        if rule["threshold"] != value:
            # The source's AC/AN shortcuts are only equivalent at its original threshold.
            if rule.pop("count_routes", None):
                chosen["parameters"]["local_override"].setdefault("disabled_count_routes", []).append(code)
            if rule.pop("alternatives", None):
                chosen["parameters"]["local_override"].setdefault("disabled_alternatives", []).append(code)
        rule["threshold"] = value
        chosen.setdefault("unavailable_criteria", {}).pop(code, None)
    chosen["parameters"]["local_override"]["thresholds"] = copy.deepcopy(thresholds)
    if enabled_codes:
        chosen["parameters"]["local_override"]["enabled_criteria"] = enabled_codes
    chosen.update(id="local-thresholds-" + preferences.context_key(identity)[:24], policy_type="LOCAL_OVERRIDE",
        label="Soglie personalizzate gene–fenotipo", source="helper:gene-phenotype-thresholds", version="pending")
    return preferences.save(identity, validate(chosen), expected_revision)


def policy_summary(identity, profile=None):
    """Small UI descriptor of the selected policy; no source fetch/evaluation."""
    profile = select(identity) if profile is None else profile
    if not profile:
        return None
    result = {key: profile.get(key) for key in ("id", "label", "policy_type", "source", "version")}
    result["criteria"] = [code for code in CODES if code in profile["criteria"]]
    if profile.get("policy_type") == "VCEP":
        namespace = profile.get("parameters", {}).get("cspec_id")
        result["cspec_id"] = namespace
        result["panel_name"] = profile.get("parameters", {}).get("panel_name") or "VCEP"
        if namespace:
            with _registry_lock:
                _, by_gene, _ = _bundled(tuple(_file_revision(RESOURCES / name) for name in _BUNDLED_FILES))
            entry = next((entry for entry, _ in by_gene.get(profile["gene"], []) if entry["id"] == namespace), None)
            if entry:
                result["panel_name"] = entry["title"].split(" Specifications", 1)[0].removeprefix("ClinGen ")
    return result


def coverage(identity):
    if os.environ.get("HELPER_ACMG_POPULATION_RULES", "").strip():
        return dict(status="LOCAL_REGISTRY", sources=[], unavailable_criteria={})
    return _default_selection(identity)[1]


def select(identity):
    """Validate/index once per file revision, then use exact O(1) context lookup."""
    configured = os.environ.get("HELPER_ACMG_POPULATION_RULES", "").strip()
    if not configured:
        return _default_selection(identity)[0]
    filename = Path(configured).expanduser().resolve()
    for _ in range(2):
        stat = filename.stat()
        stamp = (stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        with _registry_lock:
            index = _registry(str(filename), stamp)
        current = filename.stat()
        if stamp == (current.st_ino, current.st_size, current.st_mtime_ns, current.st_ctime_ns):
            modes = identity.get("inheritance", [])
            return copy.deepcopy(index.get((identity.get("gene"), identity.get("disease"), modes[0]))) if len(modes) == 1 else None
    raise ValueError("Registro delle frequenze modificato durante la lettura: riprovare")
