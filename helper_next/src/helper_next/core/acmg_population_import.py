"""Import CSpec population sources; executable released translations are hash-pinned.

Downloading a specification does not make its prose executable. Only explicitly
reviewed recipes for an unchanged source revision can produce clinical profiles.
"""
import copy
import json
from pathlib import Path

from helper_next.core.acmg_digest import digest
from helper_next.core import acmg_population_rules as rules


SUMMARY_URL = "https://cspec.genome.network/cspec/CriteriaCode/summary"
GUIDANCE_URL = "https://www.clinicalgenome.org/site/assets/files/9445/june_2025_communication_to_clingen_vceps_from_clingen_vcep_review_committee.pdf"
MODES = {
    "autosomal dominant inheritance": "AUTOSOMAL_DOMINANT", "autosomal dominant": "AUTOSOMAL_DOMINANT",
    "autosomal recessive inheritance": "AUTOSOMAL_RECESSIVE", "autosomal recessive": "AUTOSOMAL_RECESSIVE",
    "x-linked inheritance": "X_LINKED", "x-linked": "X_LINKED",
    "x-linked dominant inheritance": "X_LINKED_DOMINANT", "x-linked recessive inheritance": "X_LINKED_RECESSIVE",
}


def catalog(summary, documents, imported_on):
    if summary.get("status", {}).get("code") != 200 or not isinstance(summary.get("data"), list):
        raise ValueError("Risposta CSpec summary non valida")
    entries, seen = [], set()
    for row in summary["data"]:
        namespace, rule_id = row["svi"]["id"], row["ruleSet"]["id"]
        if (namespace, rule_id) in seen:
            raise ValueError("Ruleset CSpec duplicato")
        seen.add((namespace, rule_id))
        document = documents[namespace]
        if document.get("status", {}).get("code") != 200:
            raise ValueError("Documento CSpec non valido: " + namespace)
        data = document["data"]
        meta, linked = data["entContent"], data.get("ld", {})
        if data["entId"] != namespace:
            raise ValueError("Identificativo CSpec non corrispondente: " + namespace)
        if row["svi"]["label"].strip() != meta["title"].strip():
            raise ValueError("Summary/documento CSpec con revisioni diverse: " + namespace)
        released = any(state.get("current") is True and state.get("name") == "Released" for state in meta.get("states", []))
        rule_sets = [item for item in linked.get("RuleSet", []) if str(item["ldhId"]) == str(rule_id)]
        if len(rule_sets) != 1:
            raise ValueError("Ruleset CSpec assente/ambiguo: " + rule_id)
        content = rule_sets[0]["entContent"]
        gene_ids = {item["entId"]: item["entContent"].get("HGNC", {}).get("hgnc_id")
                    for item in linked.get("Gene", [])}
        contexts = []
        for gene in content.get("genes", []):
            symbol = gene["gene"]
            if not gene_ids.get(symbol):
                raise ValueError("Identificativo HGNC CSpec non risolto: " + symbol)
            for disease in gene.get("diseases", []):
                source_modes = [mode.get("modeOfInheritance", "") for mode in disease.get("modesOfInheritance", [])]
                if not source_modes and disease.get("preferredModeOfInheritance"):
                    source_modes = [disease["preferredModeOfInheritance"]]
                contexts.append(dict(gene=gene_ids.get(symbol), symbol=symbol,
                    disease=disease.get("preferredMondoId"), disease_label=disease.get("preferredTitle"),
                    inheritance=sorted({MODES[mode.strip().lower()] for mode in source_modes if mode.strip().lower() in MODES}),
                    source_inheritance=source_modes))
        population_codes = sorted((copy.deepcopy(code) for code in row["codes"] if code["label"] in rules.CODES),
                                  key=lambda code: (code["label"], code["strengthDescriptor"], code["text"]))
        instructions = []
        for code in linked.get("CriteriaCode", []):
            item = code["entContent"]
            if item["label"] in rules.CODES and (not item.get("gene") or set(item["gene"]) & {g["label"] for g in row["genes"]}):
                instructions.append({key: item.get(key) for key in (
                    "label", "gene", "applicability", "instructionsToUse", "additionalComments", "strengthDescriptor")})
        instructions.sort(key=lambda item: json.dumps(item, sort_keys=True))
        entry = dict(id=namespace, ruleset=rule_id, version=meta.get("version"), title=meta["title"],
            released=released,
            source=f"https://cspec.genome.network/cspec/ui/svi/doc/{namespace}?version={meta.get('version', '')}",
            document_url=row["svi"]["iri"], approved_on=meta.get("approvedOn"), doi=(meta.get("doi") or {}).get("docDoi"),
            gene_type=row["geneType"], contexts=contexts,
            general_comments=content.get("generalComments"), codes=population_codes, instructions=instructions)
        entry["population_digest"] = digest(entry)["value"]
        entries.append(entry)
    return dict(schema_version=1, imported_on=imported_on, source=SUMMARY_URL,
                summary_digest=digest(summary["data"])["value"], entries=entries)


def compile_profiles(snapshot, recipes):
    """Exact-source transcription, never thresholds parsed/guessed from prose."""
    index = {(entry["id"], entry["ruleset"]): entry for entry in snapshot["entries"]}
    profiles, used, report = [], set(), []
    for recipe in recipes["recipes"]:
        key = (recipe["document"], recipe["ruleset"])
        if key in used:
            raise ValueError("Ricetta CSpec duplicata")
        used.add(key)
        entry = index.get(key)
        publication = recipe.get("publication")
        published = bool(publication and entry and publication.get("document") == entry["id"]
            and publication.get("version") == entry["version"] and publication.get("source") == entry["source"]
            and publication.get("doi") == entry["doi"] and publication.get("released_on")
            and publication.get("html_sha256") and publication.get("history_sha256")
            and publication.get("catalog_population_digest") == entry["population_digest"]
            and publication.get("digest") == digest({k:v for k,v in publication.items() if k != "digest"})["value"])
        if not entry or not (entry["released"] or published) or entry["population_digest"] != recipe["expected_population_digest"]:
            raise ValueError("Specificazione CSpec modificata: nuova revisione richiesta per " + recipe["document"])
        if not recipe.get("review_note") or not recipe.get("gnomad_releases"):
            raise ValueError("Revisione della traduzione e della release obbligatoria")
        for variation in recipe.get("context_criteria", []):
            if not variation.get("contexts") or any(context not in recipe["contexts"] for context in variation["contexts"]):
                raise ValueError("Regole per un contesto non previsto dalla ricetta")
        matched = 0
        for context in entry["contexts"]:
            modes = context["inheritance"]
            override = next((item for item in recipe.get("context_mappings", [])
                             if (item.get("gene"), item.get("disease")) == (context["gene"], context["disease"])), None)
            if override:
                mapped_modes = override.get("inheritance")
                mapped_modes = [mapped_modes] if isinstance(mapped_modes, str) else mapped_modes
                valid_modes = isinstance(mapped_modes, list) and mapped_modes and all(mode in rules.MODES for mode in mapped_modes)
                semidominant = context["source_inheritance"] == ["Semidominant inheritance"] and mapped_modes == ["SEMIDOMINANT"]
                if ((context["source_inheritance"] and not semidominant) or modes or not override.get("source", "").startswith("https://")
                        or not override.get("review_note") or not valid_modes):
                    raise ValueError("Mappatura integrativa del contesto non verificata: " + entry["id"])
                modes = mapped_modes
            for mode in modes:
                # Multi-disease specifications do not imply interchangeable
                # dominant/recessive thresholds. A recipe lists exact contexts.
                if (context["gene"], context["disease"], mode) not in [tuple(value) for value in recipe["contexts"]]:
                    continue
                variations = [item for item in recipe.get("context_criteria", [])
                              if [context["gene"], context["disease"], mode] in item["contexts"]]
                if len(variations) > 1:
                    raise ValueError("Regole per contesto ambigue: " + entry["id"])
                criteria = variations[0]["criteria"] if variations else recipe["criteria"]
                profile = dict(id=f"cspec-{entry['id']}-{context['gene'].replace(':', '-')}-{context['disease'].replace(':', '-')}-{mode}",
                    label=f"{context['symbol']} · {context['disease_label']}",
                    gene=context["gene"], disease=context["disease"], inheritance=mode, validated=True,
                    source=entry["source"], version=entry["version"], policy_type="VCEP",
                    gnomad_releases=recipe["gnomad_releases"], criteria=copy.deepcopy(criteria),
                    unavailable_criteria=copy.deepcopy((variations[0] if variations else recipe).get("unavailable_criteria", {})),
                    parameters=dict(cspec_id=entry["id"], source_digest=entry["population_digest"],
                        doi=entry["doi"], imported_on=snapshot["imported_on"],
                        transcription_review=recipe["review_note"],
                        release_guidance=GUIDANCE_URL, minimum_an_policy=recipe["minimum_an_policy"]))
                if recipe.get("applicability") is not None:
                    profile["parameters"]["applicability"] = copy.deepcopy(recipe["applicability"])
                if recipe.get("source_verified_on"):
                    profile["parameters"]["source_verified_on"] = recipe["source_verified_on"]
                if recipe.get("required_review"):
                    profile["parameters"]["required_review"] = recipe["required_review"]
                if override:
                    profile["parameters"]["context_mapping"] = copy.deepcopy(override)
                if published:
                    profile["parameters"].update(source_basis="PUBLISHED_VERSION_HTML", publication=copy.deepcopy(publication))
                profiles.append(rules.validate(profile))
                matched += 1
        if matched != len(recipe["contexts"]):
            raise ValueError("Contesto gene/malattia/ereditarietà non verificato nella fonte " + recipe["document"])
        report.append(dict(document=entry["id"], profiles=matched, criteria=sorted(recipe["criteria"])))
    keys = [(p["gene"], p["disease"], p["inheritance"]) for p in profiles]
    if len(keys) != len(set(keys)):
        raise ValueError("Profili VCEP ambigui")
    return dict(schema_version=1, imported_on=snapshot["imported_on"],
                catalog_digest=digest(snapshot)["value"], profiles=profiles, translations=report)


def write_json(path, value):
    """Atomic artifact replacement after validation; no runtime network reads."""
    import os
    import tempfile
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
