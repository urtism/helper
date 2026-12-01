"""Read-only, context-explicit population audit exports over existing caches."""
from collections import Counter
from contextlib import closing
import csv
from datetime import datetime, timezone
from functools import lru_cache
import gzip
import json
import math
import operator
from pathlib import Path
import sqlite3

from helper_next.core import acmg_context, acmg_population_rules as rules
from helper_next.core import acmg_population as population
from helper_next.core.acmg_population_absence import LOCAL_POLICY_BASIS
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_population import VERSION
from helper_variants import gene_phenotype


FIELDS = (
    "variante", "genoma", "campioni", "gene", "gene_id", "fenotipo", "fenotipo_id", "ereditarieta", "trascritti",
    "criterio", "esito", "attivato", "forza", "tipo_regola", "regola_id", "vcep", "versione_regola", "fonte_regola",
    "percorso", "dataset", "release_gnomad", "allele_interrogato", "alleli_fonti", "popolazione", "metrica", "valore_confrontato", "operatore", "soglia",
    "af_popolazione", "ac", "an", "af_dataset", "ac_dataset", "an_dataset", "faf95_dataset", "origine_faf95",
    "assente_gnomad", "assenza_qualificata", "coverage_regionale_sufficiente", "coverage_utilizzato", "normalizzazione",
    "coverage_exome_media", "coverage_exome_minima", "coverage_exome_frazione20_minima", "coverage_exome_basi", "coverage_exome_esito",
    "coverage_genome_media", "coverage_genome_minima", "coverage_genome_frazione20_minima", "coverage_genome_basi", "coverage_genome_esito",
    "requisito_coverage", "dati_confronto", "condizioni_regola", "dati_dataset", "calcolo", "fonti_separate", "motivo", "status_sorgente", "evidence_id", "note_contesto",
)
STATUS_LABELS = {"MET": "Soddisfatto", "NOT_MET": "Non soddisfatto", "NOT_EVALUABLE": "Non valutabile",
                 "SUPERSEDED": "Già coperto da BA1", "EXCLUDED": "Escluso"}


def _json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def read_index(database):
    """Read one SQLite transaction; omit raw VCFs, genotypes and patient metadata."""
    filename = Path(database).resolve()
    with closing(sqlite3.connect(filename.as_uri() + "?mode=ro", uri=True)) as connection:
        connection.row_factory = sqlite3.Row
        connection.execute("BEGIN")
        variants = {r["id"]: dict(r,annotations=[],samples=[]) for r in connection.execute(
            "SELECT id,reference_build,chromosome,position,reference,alternate FROM variants ORDER BY id")}
        samples = {}
        for r in connection.execute("SELECT DISTINCT c.variant_id,s.id,s.sample_key,s.display_name FROM calls c "
                "JOIN analyses a ON a.id=c.analysis_id JOIN samples s ON s.id=a.sample_id ORDER BY c.variant_id,s.id"):
            samples[r["id"]] = dict(id=r["id"],key=r["sample_key"],label=r["display_name"])
            variants[r["variant_id"]]["samples"].append(r["sample_key"])
        groups, count, malformed = {}, 0, 0
        for row in connection.execute("SELECT id,variant_id,gene,transcript,canonical,consequence,metadata_json FROM annotations "
                                      "ORDER BY variant_id,canonical DESC,id"):
            count += 1
            try:
                fields = json.loads(row["metadata_json"]).get("fields") or {}
            except (ValueError,TypeError):
                fields, malformed = {}, malformed + 1
            fields = {key:fields[key] for key in ("HGNC_ID","HGNC","Gene","Gene_ID","Ensembl_Gene_ID") if key in fields}
            key = (row["variant_id"],row["gene"],_json(fields))
            if key not in groups:
                item = dict(id=row["id"],gene=row["gene"],transcript=row["transcript"],canonical=row["canonical"],
                            metadata={"fields":fields},transcripts=[],consequences=[])
                groups[key] = item
                variants[row["variant_id"]]["annotations"].append(item)
            item = groups[key]
            if row["transcript"] not in item["transcripts"]:
                item["transcripts"].append(row["transcript"])
            if row["consequence"] and row["consequence"] not in item["consequences"]:
                item["consequences"].append(row["consequence"])
    return dict(schema_version=1,run=filename.parents[2].name,snapshot_at=datetime.now(timezone.utc).isoformat(),
                source_annotations=count,malformed_annotations=malformed,samples=list(samples.values()),variants=list(variants.values()))


def _identity(variant):
    build = variant["reference_build"]
    return dict(assembly={"hg19": "GRCh37", "hg38": "GRCh38"}.get(build, build),
                chromosome=variant["chromosome"].removeprefix("chr"), position=variant["position"],
                reference=variant["reference"], alternate=variant["alternate"])


def contexts(variant, lookup_gene):
    """Deduplicate transcripts; enumerate alternatives without selecting a patient phenotype."""
    catalog = acmg_context.build(variant, lookup_gene=lookup_gene)
    annotations = {a["id"]: a for a in variant.get("annotations", [])}
    found = {}
    for annotation in catalog["annotations"]:
        source = annotations[annotation["annotation_id"]]
        choices = annotation["contexts"] or [dict(context=dict(gene=annotation.get("gene"), disease=None, inheritance_modes=[]))]
        for choice in choices:
            context = choice["context"]
            gene, disease = context.get("gene") or {}, context.get("disease") or {}
            modes = context.get("inheritance_modes") or [""]
            for mode in modes:
                key = (gene.get("identifier") or annotation["gene_symbol"], disease.get("identifier"), mode)
                if key not in found:
                    found[key] = dict(gene=gene.get("identifier"), gene_label=annotation["gene_symbol"],
                        disease=disease.get("identifier"), disease_label=disease.get("label", ""), inheritance=[mode] if mode else [],
                        transcripts=set(), status="SCENARIO_DISPONIBILE" if disease and mode in rules.MODES else "MISSING_INHERITANCE" if disease else annotation["status"],
                        note="Contesto disponibile nelle fonti locali; non selezionato come fenotipo del paziente")
                found[key]["transcripts"].update(source.get("transcripts") or [source.get("transcript", "")])
    if not found:
        found[("", None, "")] = dict(gene=None, gene_label="", disease=None, disease_label="", inheritance=[],
                                      transcripts=set(), status="MISSING_ANNOTATIONS", note="Annotazioni strutturate assenti")
    return list(found.values())


def _policy(profile, code):
    profile = profile or {}
    kind = profile.get("policy_type")
    parameters = profile.get("parameters") or {}
    source = profile.get("source", "")
    if code == "BA1" and parameters.get("general_ba1_source"):
        label, source = "Generale ACMG/ClinGen", parameters["general_ba1_source"]
    elif kind == "VCEP":
        label = "VCEP specifico"
    elif kind == "LOCAL_STANDARD":
        label = "Standard locale"
    elif kind == "LOCAL_OVERRIDE":
        base = parameters.get("local_override", {}).get("base_source", "")
        label = "Personalizzata (base VCEP)" if parameters.get("cspec_id") else "Personalizzata (base standard)"
        source = source + ("; base: " + base if base else "")
    elif kind == "GENERAL_ACMG":
        label = "Generale ACMG/ClinGen"
    else:
        label = "Registro esterno" if profile else "Nessuna regola disponibile"
    if code not in profile.get("criteria", {}):
        label = "Non implementato per il contesto"
    return label, source


def _complete_coverage(row):
    return (isinstance(row, dict) and row.get("status") == "ADEQUATE" and row.get("adequate") is True
            and type(row.get("positions_evaluated")) is int and row["positions_evaluated"] > 0
            and row["positions_evaluated"] == row.get("positions_expected")
            and rules.number(row.get("mean_min")) and row["mean_min"] >= 20
            and rules.number(row.get("over_20_min")) and .8 <= row["over_20_min"] <= 1)


def _coverage(evaluation, packet):
    raw = (packet or {}).get("data") or {}
    summary = evaluation.get("source_summary") or {}
    region = summary.get("region_coverage") or raw.get("region_coverage") or {}
    rows = region.get("datasets") or {}
    qualified = summary.get("covered_absence") or raw.get("covered_absence") or {}
    rows = {name: ({**row, **row["locus"]} if isinstance(row.get("locus"), dict) else row)
            for name, row in rows.items()}
    columns = {}
    for name, prefix in (("exomes", "exome"), ("genomes", "genome")):
        row = rows.get(name) or {}
        used = (qualified.get("datasets") or {}).get(name) or {}
        columns.update({"coverage_" + prefix + "_" + suffix: value for suffix, value in (
            ("media", row.get("mean")), ("minima", row.get("mean_min")),
            ("frazione20_minima", row.get("over_20_min")),
            ("basi", f"{row.get('positions_evaluated')}/{row.get('positions_expected')}" if row else ""),
            ("esito", "ADEQUATE_WITH_WARNING" if used.get("fraction_advisory") or used.get("depth_advisory")
             else row.get("status", "NON_DISPONIBILE")))})
    retrieval = summary.get("retrieval_status") or raw.get("retrieval_status")
    absent = True if retrieval == "NOT_FOUND" else False if retrieval == "FOUND" else None
    if "cohorts" in raw and not summary:
        states = [c.get("retrieval_status") for c in raw["cohorts"].values()]
        absent = True if states and all(s == "NOT_FOUND" for s in states) else False if "FOUND" in states else None
    return columns, rows, absent, qualified


def criterion_rows(variant, context, evaluation, packet):
    from helper_next.core.acmg_population_evaluability import build as population_evaluability
    checks = evaluation.get("evaluability") or population_evaluability(evaluation)
    identity = _identity(variant)
    profile = evaluation.get("profile") or {}
    common = dict(variante=f"chr{identity['chromosome']}:{identity['position']} {identity['reference']}>{identity['alternate']}",
        genoma=identity["assembly"], campioni=" | ".join(sorted(variant.get("samples", []))), gene=context["gene_label"],
        gene_id=context.get("gene"), fenotipo=context["disease_label"], fenotipo_id=context.get("disease"),
        ereditarieta=" | ".join(context["inheritance"]), trascritti=" | ".join(sorted(context["transcripts"])),
        regola_id=profile.get("id"), vcep=(profile.get("parameters") or {}).get("cspec_id"),
        versione_regola=profile.get("version"), release_gnomad=evaluation.get("release"),
        evidence_id=evaluation.get("evidence_id"), status_sorgente=packet.get("status"),
        note_contesto=context["status"] + ": " + context["note"])
    coverage_columns, coverage, absent, qualified = _coverage(evaluation, packet)
    common.update(coverage_columns, assente_gnomad="SI" if absent is True else "NO" if absent is False else "SCONOSCIUTO",
        assenza_qualificata=qualified.get("status", "NON_APPLICABILE"),
        coverage_regionale_sufficiente="SI" if qualified.get("status") == "QUALIFIED"
            or any(_complete_coverage(row) for row in coverage.values())
            else "NO" if coverage else "NON_DISPONIBILE",
        normalizzazione=(qualified.get("normalization") or {}).get("method"))
    evidence = evaluation.get("evidence") or {}
    dataset_facts = {name:{key:row.get(key) for key in ("presence","ac","an","af","ac_hom","ac_hemi","filters","flags","coverage","grpmax_faf95","grpmax_faf95_population","release","subset")}
                     for name,row in evidence.items()}
    raw = packet.get("data") or {}
    source_allele = (evaluation.get("source_summary") or {}).get("allele") or {key:raw.get(field) for key,field in zip(
        ("assembly","chromosome","position","reference","alternate"),("reference_build","chromosome","position","reference","alternate"))}
    lookup = (f"{source_allele['assembly']} chr{source_allele['chromosome']}:{source_allele['position']} {source_allele['reference']}>{source_allele['alternate']}"
              if source_allele.get("position") else "")
    source_alleles = {name:item.get("source_allele") for name,item in evaluation.get("historical_sources",{}).items()}
    for outcome in evaluation["results"]:
        code, dataset = outcome["code"], outcome.get("dataset", "joint")
        row = {key: None for key in FIELDS}
        row.update(common)
        selected = evidence.get(dataset) or {}
        calc = dict(outcome.get("calculation") or {})
        if source_alleles and calc.get("fallback_from") != "non_cancer":
            row["coverage_regionale_sufficiente"] = "VEDI_COORTI_STORICHE"
        calc["evaluability"] = checks[code]
        scope_projection = (evaluation.get("source_summary") or {}).get("scope_projection")
        if scope_projection is not None:
            calc["scope_projection"] = scope_projection
        if outcome.get("frequency_selection"):
            calc["frequency_selection"] = outcome["frequency_selection"]
        rule = profile.get("criteria", {}).get(code) or {}
        ac, an = outcome.get("ac"), outcome.get("an")
        observed = calc.get("observed_af")
        if observed is None and type(ac) is int and type(an) is int and an > 0:
            observed = ac / an
        kind, source = _policy(profile, code)
        if calc.get("fallback_from") == "non_cancer":
            kind, source = "Regola locale HELPER · coorte completa", calc["source"]
            row.update(release_gnomad=calc["gnomad_release"], status_sorgente=(evaluation.get("source_summary") or {}).get("status"))
        elif calc.get("policy_basis") == population.COMBINED_SEX_POLICY:
            kind, source = "Regola locale HELPER · conteggi XX + XY", calc["source"]
        elif calc.get("policy_basis") == LOCAL_POLICY_BASIS:
            kind, source = "Standard locale per assenza verificata", calc["source"]
        facts = []
        failed_condition = calc.get("failed_condition")
        if failed_condition:
            facts.append(f"Condizione {failed_condition['name']}: AC({failed_condition['population']})={failed_condition['value']}; "
                         f"massimo={failed_condition['threshold']}; AN={failed_condition['an']}; AF osservata={failed_condition['observed_af']}")
        if outcome.get("route") == "COVERED_ABSENCE":
            if calc.get("comparison_af") == 0:
                facts.append("AF operativa per PM2 = 0")
            for name, item in (calc.get("datasets") or {}).items():
                facts.append(f"{name}: {item['positions_evaluated']} basi, profondità minima {item['mean_min']:.5g}×, "
                             f"frazione minima a 20× {item['over_20_min']:.5g}")
        elif outcome.get("value") is not None:
            facts.append(f"{outcome.get('metric')}={outcome['value']} {outcome.get('operator')} {outcome.get('threshold')}")
            if ac is not None and an is not None:
                facts.append(f"AC/AN={ac}/{an}; AF osservata={observed}")
            if outcome.get("population"):
                facts.append("popolazione=" + outcome["population"])
        details = []
        if outcome.get("source_results"):
            for result in outcome["source_results"]:
                name = result.get("dataset")
                details.append({**{key: result.get(key) for key in ("dataset", "status", "metric", "value", "population", "ac", "an", "reason")},
                                "dati_dataset": dataset_facts.get(name)})
        row.update(criterio=code, esito=outcome["status"], attivato="SI" if outcome["status"] == "MET" else "NO",
            forza=outcome.get("strength"), tipo_regola=kind, fonte_regola=source,
            percorso=outcome.get("route") or calc.get("activation_route") or calc.get("method") or "QUANTITATIVO",
            allele_interrogato=lookup, alleli_fonti=_json(source_alleles) if source_alleles else "",
            dataset=dataset, popolazione=outcome.get("population") or ("TOTALE" if type(ac) is int and type(an) is int else None), metrica=outcome.get("metric"),
            valore_confrontato=outcome.get("value"), operatore=outcome.get("operator"), soglia=outcome.get("threshold"),
            af_popolazione=observed, ac=ac, an=an, af_dataset=selected.get("af"), ac_dataset=selected.get("ac"),
            an_dataset=selected.get("an"), faf95_dataset=selected.get("grpmax_faf95"), origine_faf95=outcome.get("faf_source"),
            coverage_utilizzato=" | ".join((calc.get("datasets") or {}).keys()),
            requisito_coverage=_json({key: rule[key] for key in ("minimum_coverage", "minimum_exome_coverage", "coverage_scope", "coverage_operator", "covered_absence_policy") if key in rule}),
            dati_confronto="; ".join(facts), condizioni_regola=_json(rule), dati_dataset=_json(dataset_facts),
            calcolo=_json(calc) if calc else "", fonti_separate=_json(details) if details else "", motivo=outcome.get("reason"))
        yield row


def audit(bundle, *, lookup_gene=None, reader_factory=PopulationReader, progress=None):
    """Each genomic allele has a bounded reader shared only across its contexts."""
    lookup = lru_cache(maxsize=512)(lookup_gene or gene_phenotype.query_gene)
    rows = []
    for index, variant in enumerate(bundle["variants"], 1):
        reader = reader_factory()
        for context in contexts(variant, lookup):
            identity = {**_identity(variant), **{key: context[key] for key in ("gene", "disease", "inheritance")}}
            if context["status"] == "SCENARIO_DISPONIBILE":
                try:
                    evaluated = reader.evaluate(identity)
                    packet = reader._packet(identity)
                except (ValueError, TypeError, KeyError, OSError) as exc:
                    packet = dict(status="ERROR", data=None)
                    evaluated = dict(profile=None, results=[dict(code=code,status="NOT_EVALUABLE",reason="Errore di valutazione: " + str(exc)) for code in rules.CODES])
            else:
                packet = reader._packet(identity)
                evaluated = population.evaluate(identity, packet)
                for outcome in evaluated["results"]:
                    outcome["reason"] = context["status"] + ": " + outcome["reason"]
            rows.extend(criterion_rows(variant, context, evaluated, packet))
        if progress and (index % 100 == 0 or index == len(bundle["variants"])):
            progress(index, len(bundle["variants"]), len(rows))
    variants = {(r["genoma"], r["variante"]) for r in rows}
    summary = dict(run=bundle.get("run"), created_at=datetime.now(timezone.utc).isoformat(), snapshot_at=bundle.get("snapshot_at"),
        evaluator_version=VERSION, variants=len(variants), samples=bundle.get("samples", []), rows=len(rows),
        contexts=len(rows) // 3, source_annotations=bundle.get("source_annotations"),
        variants_any_evaluable=len({(r["genoma"],r["variante"]) for r in rows if r["esito"] in {"MET","NOT_MET","SUPERSEDED"}}),
        variants_any_met=len({(r["genoma"],r["variante"]) for r in rows if r["esito"] == "MET"}),
        outcomes={code: dict(Counter(r["esito"] for r in rows if r["criterio"] == code)) for code in rules.CODES},
        policies=dict(Counter(r["tipo_regola"] for r in rows)),
        blockers=[dict(reason=key,count=value) for key,value in Counter(r["motivo"] for r in rows if r["esito"] == "NOT_EVALUABLE").most_common(20)],
        limitations=["Contesti alternativi disponibili: nessun fenotipo del paziente è selezionato o inferito.",
            "Criteri di popolazione soltanto: il report non è una classificazione ACMG completa.",
            "Valutazione offline con cache e soglie locali attuali; nessuna nuova acquisizione remota.",
            "Standard locali e personalizzazioni non sono soglie universali ACMG/ClinGen.",
            "La policy locale PM2 richiede almeno 10× di profondità media per ogni base necessaria. "
            "Profondità sotto 20× o quota di campioni a ≥20× sotto l’80% generano un avviso. "
            "Il report indica quando l'assenza verificata attiva la regola locale e riporta gli avvisi sui requisiti del profilo."])
    return rows, summary


def _csv_cell(value):
    if isinstance(value, str) and value.startswith(("=", "+", "-", "@")):
        return "'" + value
    return value


def check_rows(rows):
    """Independent arithmetic/export consistency; not clinical validation."""
    issues, groups, covered, numerical = [], {}, 0, 0
    comparisons = {">":operator.gt,">=":operator.ge,"<":operator.lt,"<=":operator.le}
    for row in rows:
        key = tuple(row.get(k) for k in ("variante","genoma","gene_id","fenotipo_id","ereditarieta"))
        groups.setdefault(key,[]).append(row)
        def issue(message):
            issues.append(dict(variant=row["variante"],issue=message))
        if row["attivato"] != ("SI" if row["esito"] == "MET" else "NO"):
            issue("Activation/status mismatch")
        ac,an,af = (row.get(k) for k in ("ac","an","af_popolazione"))
        if type(ac) is int and type(an) is int and an > 0 and af is not None:
            if not math.isclose(af,ac/an,rel_tol=1e-9,abs_tol=1e-12):
                issue("Observed AF differs from selected AC/AN")
        if row["esito"] != "MET":
            continue
        if row["percorso"] == "COVERED_ABSENCE":
            covered += 1
            if (any(row[k] is not None for k in ("af_popolazione","ac","an","valore_confrontato","soglia"))
                    or row["coverage_regionale_sufficiente"] != "SI" or row["assenza_qualificata"] != "QUALIFIED"
                    or not row["coverage_utilizzato"] or not row["normalizzazione"]):
                issue("Invalid or fabricated covered-absence data")
        elif row["operatore"] in comparisons and row["valore_confrontato"] is not None and row["soglia"] is not None:
            numerical += 1
            if not comparisons[row["operatore"]](row["valore_confrontato"],row["soglia"]):
                issue("Positive result fails reported numerical comparison")
    for key,items in groups.items():
        if sorted(r["criterio"] for r in items) != ["BA1","BS1","PM2"]:
            issues.append(dict(variant=key[0],issue="Missing or duplicated criterion in context"))
        if len({r["criterio"] for r in items if r["esito"] == "MET"}) > 1:
            issues.append(dict(variant=key[0],issue="Multiple correlated positive population criteria"))
    return dict(rows_checked=len(rows),contexts_checked=len(groups),covered_absence_positive_rows=covered,
        numerical_positive_rows=numerical,issues=issues,status="PASS" if not issues else "REVIEW_REQUIRED",
        scope="Technical report consistency checks only; not independent clinical validation")


def export(rows, summary, output, *, validation=None):
    """Generate portable local artifacts; do not touch clinical databases."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    checks = check_rows(rows)
    (output / "controlli_integrita.json").write_text(json.dumps(checks,indent=2),encoding="utf-8")
    for filename, selected in (("criteri_completi.csv", rows), ("criteri_soddisfatti.csv", [r for r in rows if r["esito"] == "MET"])):
        with (output / filename).open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter=";")
            writer.writeheader()
            writer.writerows({key: _csv_cell(row.get(key)) for key in FIELDS} for row in selected)
    payload = dict(summary=summary, validation=validation or {}, columns=FIELDS,
                   rows=[[row.get(key) for key in FIELDS] for row in rows])
    with gzip.open(output / "report_data.json.gz", "wt", encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    (output / "riepilogo.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    if validation:
        (output / "validazione_riferimenti.json").write_text(json.dumps(validation, ensure_ascii=False, indent=2), encoding="utf-8")
    import base64
    template = (Path(__file__).parent / "resources/acmg_population_report.html").read_text()
    encoded = base64.b64encode(gzip.compress(_json(payload).encode(), mtime=0)).decode()
    (output / "report.html").write_text(template.replace("__REPORT_PAYLOAD__", encoded), encoding="utf-8")
    return output / "report.html"
