"""Coordinate ACMG evaluation for the web API and run preparation."""
import json
import sqlite3
import uuid
from contextlib import contextmanager
from dataclasses import asdict, dataclass, replace
from functools import cached_property
from typing import Callable, Optional

from helper_next.core import acmg_automatic_store as automatic_store
from helper_next.core.acmg_cache_writer import write_batch
from helper_next.core import acmg_classification as classification
from helper_next.core import acmg_classification_store as saved_classification
from helper_next.core import acmg_context
from helper_next.core import acmg_evidence_store
from helper_next.core.acmg_evaluator_store import evaluator_results
from helper_next.core import acmg_molecular_impact
from helper_next.core import acmg_population
from helper_next.core import acmg_population_rules
from helper_next.core import acmg_pvs1_store as saved_pvs1
from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_pvs1_mechanism import resolve_pvs1_mechanism
from helper_next.core.acmg_sources import SourceManager as SourceManager
from helper_next.core.acmg_transcripts import primary_chromosome
from helper_variants import query, store as variant_store
from pvs1.calculator import calculate_pvs1, LEGACY_REGION_REASON, RULESET_VERSION
from pvs1.models import PVS1Input, PVS1Result


MANUAL_STRENGTHS = {"VERY_STRONG", "STRONG", "MODERATE", "SUPPORTING", "NONE"}
_PVS1_PREDICTED_CONSEQUENCES = {"start_lost", "stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}
_PVS1_CODES = ("PVS1",)


def evaluate_automatic(payload, entry, *, interactive=True):
    """Evaluate one indexed variant, serializing concurrent work for its sample."""
    record = entry["record"]
    run_dir = record["run_dir"]
    sample_id, variant_id = int(payload["sample_id"]), int(payload["variant_id"])
    with automatic_store.evaluation_lock(run_dir, sample_id, variant_id), write_batch(run_dir):
        database = entry["database"]
        if not database.is_file():
            raise FileNotFoundError("Variant index is not available for this run")
        return _evaluate_automatic(payload, database, record, interactive=interactive)


def prepare_automatic_classification(payload, entry):
    """Prepare molecular results for the run; tables apply current population evidence in batches."""
    result = evaluate_automatic(payload, entry, interactive=False)
    return {"automatic": [{"error": item["error"]} for item in result["automatic"] if item.get("error")]}


def _evaluate_automatic(payload, database, record, *, interactive):
    """Reuse durable automatic results; user worksheets always take precedence."""
    run_dir = record["run_dir"]
    detail = query._variant_detail(database, int(payload["sample_id"]), int(payload["variant_id"]))
    if detail is None:
        raise ValueError("Variante non disponibile per questo campione")
    source = automatic_store.source_revision(detail["reference_build"], record,
                                             [annotation["gene"] for annotation in detail["annotations"] if annotation.get("gene")])
    inputs = automatic_store.input_revisions(database, [int(payload["variant_id"])])[int(payload["variant_id"])]
    # Keep the same representative ordering as the Variants table.
    with variant_store.connect(database) as db:
        rows = db.execute("SELECT id,gene FROM annotations WHERE variant_id=? AND transcript<>'' "
                          "ORDER BY canonical DESC, CASE impact WHEN 'HIGH' THEN 0 WHEN 'MODERATE' THEN 1 "
                          "WHEN 'LOW' THEN 2 WHEN 'MODIFIER' THEN 3 ELSE 4 END,release_id DESC,id",
                          (int(payload["variant_id"]),)).fetchall()
    main_ids = {}
    for row in rows:
        if row["gene"]:
            main_ids.setdefault(row["gene"].upper(), row["id"])
    main = [annotation for annotation in detail["annotations"] if annotation["id"] in main_ids.values()]
    catalog = acmg_context.build({**detail, "annotations": main}, lookup_gene=automatic_store.gene_knowledge)
    items = classification_summaries(payload, database, record["run_dir"])["items"]
    automatic, mains = [], []
    # One durable evaluator owns the molecular snapshot. Live readers can be
    # added independently and run only when results are requested.
    (prepare,) = (evaluator.prepare for evaluator in AUTOMATIC_EVALUATORS if evaluator.prepare)
    ready = True
    for annotation in main:
        selected = next(item for item in catalog["annotations"] if item["annotation_id"] == annotation["id"])
        mains.append(dict(gene=annotation["gene"], annotation_id=annotation["id"], transcript=annotation["transcript"]))
        ready = ready and selected["cache_status"] == "ready" and not selected["cache_refreshing"]
        evaluate_prepared = prepare(detail, annotation, record, source, inputs, interactive=interactive)
        for candidate in selected["contexts"]:
            context = candidate["context"]
            for mode in context.get("inheritance_modes") or [None]:
                choice = {**candidate, "context": {**context, "inheritance_modes": [mode] if mode else []}}
                selection = dict(run_id=payload["run_id"], sample_id=payload["sample_id"], variant_id=payload["variant_id"],
                                 annotation_id=annotation["id"], transcript=annotation["transcript"], context_id=choice["id"],
                                 interpretation_context=choice["context"])
                identity = dict(gene=context["gene"]["identifier"], disease=context["disease"]["identifier"],
                                transcript=annotation["transcript"], inheritance=[mode] if mode else [])
                result = dict(identity=identity, annotation_id=annotation["id"], context_id=choice["id"], automatic=True,
                              assessment=classification.combine([]))
                try:
                    if mode is None:
                        raise ValueError("Ereditarietà non disponibile per questa associazione")
                    _, identity, signature = saved_selection(selection, database, record, choice=choice)
                    result["identity"] = identity
                    saved = saved_classification.latest(run_dir, identity, resolve_evidence=False)
                    if saved:
                        stale = worksheet_needs_review(WorksheetContext(run_dir, identity, signature), saved)
                        for summary in items:
                            if summary["identity"] == identity:
                                summary["needs_review"] = stale
                        if not stale:
                            continue  # A saved user worksheet always takes precedence.
                    result = evaluate_prepared(result, selection, choice, signature)
                except (ValueError, KeyError, TypeError, OSError, sqlite3.Error) as exc:
                    result["error"] = str(exc)
                    result["assessment"]["requires_review"] = True
                automatic.append(result)
    if interactive:
        with automatic_view(run_dir, (result["identity"] for result in automatic)) as apply_view:
            automatic = [apply_view(result) for result in automatic]
    return dict(items=items, automatic=automatic, mains=mains, contexts=catalog, context_ready=ready,
                automatic_criteria=[code for evaluator in AUTOMATIC_EVALUATORS for code in evaluator.codes])


def _prepare_pvs1(detail, annotation, record, source, inputs, *, interactive):
    """Reuse the molecular analysis and its failure across contexts of one transcript."""
    run_dir = record["run_dir"]
    splice = "splice" in (annotation.get("consequence") or "").lower()
    molecular = {}

    def evaluate(result, selection, choice, signature):
        identity = result["identity"]
        previous_pvs1 = saved_pvs1.latest(run_dir, identity)
        cache_signature = digest([signature, source, inputs, previous_pvs1])["value"]
        cached = automatic_store.load(run_dir, identity, cache_signature)
        if cached:
            cached_pvs1 = cached[0].get("pvs1") or {}
            # Archived evaluations keep their original rationale.
            if "manual" not in cached_pvs1 and LEGACY_REGION_REASON in (cached_pvs1.get("reason") or ""):
                cached = None
        if cached:
            result, snapshot = cached
            if result.get("pvs1"):
                result["pvs1"] = _pvs1_result_for_display(result["pvs1"], snapshot)
            for criterion in result["assessment"]["criteria"]:
                if interactive and criterion.get("origin") == "PVS1_AUTO":
                    criterion["pvs1_evaluation_id"] = saved_pvs1.remember(
                        run_dir, selection, identity, signature, snapshot)
            return result
        if previous_pvs1 and not saved_pvs1.needs_review(previous_pvs1, signature):
            snapshot = previous_pvs1["snapshot"]
            evaluated = _pvs1_result_for_display(snapshot["result"], snapshot)
            manual = bool(snapshot.get("strength_override"))
            criteria = []
            if evaluated.get("applied_strength") and (evaluated["status"] in {"ACTIVE", "REQUIRES_REVIEW"} or manual):
                criteria.append(dict(code="PVS1", strength=evaluated["applied_strength"], origin="PVS1_SAVED",
                                     pvs1_revision=previous_pvs1["revision"], source="HELPER PVS1 salvato"))
            _combine_pvs1(result, criteria, evaluated, splice=splice, manual=manual)
            automatic_store.save(run_dir, identity, cache_signature, result, snapshot, source, inputs)
            return result
        sample, origin, warnings, assessment = prepare_pvs1_input(detail, annotation, choice)
        fields = annotation.get("metadata", {}).get("fields", {})
        terms = set((annotation.get("consequence") or "").replace(",", "&").split("&"))
        needs_product = (bool(terms & _PVS1_PREDICTED_CONSEQUENCES)
                         or any(str(key).lower().startswith("spliceai") for key in fields)) and sample.disease_context.get("molecular_mechanism") == "LoF"
        if origin != "EXISTING_PVS1_INPUT" and needs_product and "impact" not in molecular:
            molecular["impact"] = None
            try:
                molecular["impact"] = acmg_molecular_impact.analyze_transcripts(detail, annotation, selected_only=True, record=record)
            except (ValueError, KeyError, TypeError, OSError, sqlite3.Error) as exc:
                molecular["error"] = str(exc)
        if origin != "EXISTING_PVS1_INPUT" and needs_product and molecular.get("error"):
            raise ValueError(molecular["error"])
        response = pvs1_response(sample, origin, warnings, assessment, molecular.get("impact") if origin != "EXISTING_PVS1_INPUT" else None)
        evaluated = response["result"]
        snapshot = saved_pvs1.compact_snapshot(response, annotation)
        impact = response["molecular_impact"]
        if impact:
            row = next((row for row in impact["transcripts"] if row.get("selected")), {})
            snapshot["reference_files"].update(acmg_molecular_impact.reference_files(detail, annotation, row.get("transcript")))
        criteria = []
        if evaluated["applied_strength"]:
            token = (saved_pvs1.remember(run_dir, selection, identity, signature, snapshot)
                     if interactive else uuid.uuid4().hex)
            criteria.append(dict(code="PVS1", strength=evaluated["applied_strength"], origin="PVS1_AUTO",
                                 pvs1_evaluation_id=token, source="HELPER PVS1 automatico · " + annotation["transcript"]))
        _combine_pvs1(result, criteria, evaluated, splice=splice)
        automatic_store.save(run_dir, identity, cache_signature, result, snapshot, source, inputs)
        return result

    return evaluate


def _combine_pvs1(result, criteria, evaluated, *, splice, manual=None):
    detail = {key: evaluated.get(key) for key in ("status", "reason", "applied_strength", "requires_review", "missing_data")}
    if manual is not None:
        detail["manual"] = manual
    outcome = classification.AutomaticOutcome(criteria, {"pvs1": detail}, bool(evaluated.get("requires_review")))
    result.update(classification.combine_automatic(result, [(_PVS1_CODES, outcome)], splice=splice))
    if criteria:
        flag_applied_pvs1_review(result["assessment"], evaluated)


@dataclass(frozen=True)
class WorksheetContext:
    run_dir: str
    identity: dict
    signature: str

    @cached_property
    def pvs1(self):
        return classification_pvs1(self.run_dir, self.identity, self.signature)


@dataclass(frozen=True)
class CriterionOrigin:
    name: str
    reference: str
    reference_error: str
    verify: Callable
    hex_length: Optional[int] = None

    def normalize_reference(self, value):
        if self.hex_length is None:
            valid = type(value) is int and value > 0
        else:
            valid = (isinstance(value, str) and len(value) == self.hex_length
                     and all(char in "0123456789abcdef" for char in value))
        if not valid:
            raise ValueError(self.reference_error)
        return value


@dataclass(frozen=True)
class AutomaticEvaluator:
    codes: tuple
    prepare: Optional[Callable] = None
    reader: Optional[Callable] = None
    origins: tuple = ()
    needs_review: Optional[Callable] = None


def _population_reader(identities, *, results):
    return PopulationReader(identities, results=results).outcome


def criterion_origin(code, origin):
    for evaluator in AUTOMATIC_EVALUATORS:
        if code in evaluator.codes:
            for provenance in evaluator.origins:
                if provenance.name == origin:
                    return provenance
    raise ValueError("Origine del criterio non valida")


def verify_worksheet(context, assessment):
    """Verify the provenance of each proposed criterion before storing a revision."""
    for row in assessment["criteria"]:
        if row["origin"] != "MANUAL":
            criterion_origin(row["code"], row["origin"]).verify(context, row, assessment)


def worksheet_needs_review(context, record):
    if not record:
        return False
    if record["signature"] != context.signature or record["assessment"].get("version") != classification.VERSION:
        return True
    for row in record["assessment"]["criteria"]:
        origin = row.get("origin", "MANUAL")
        if origin != "MANUAL":
            try:
                criterion_origin(row["code"], origin)
            except ValueError:
                return True
    return any(evaluator.needs_review(context, record) for evaluator in AUTOMATIC_EVALUATORS if evaluator.needs_review)


def _verify_saved_pvs1(context, row, assessment):
    pvs1 = context.pvs1
    if not pvs1 or pvs1["needs_review"] or pvs1["revision"] != row["pvs1_revision"] or pvs1["strength"] != row["strength"]:
        raise ValueError("Il PVS1 importato è cambiato: riapri la scheda e controlla il criterio")
    flag_applied_pvs1_review(assessment, pvs1)


def _verify_automatic_pvs1(context, row, assessment):
    try:
        evidence = saved_pvs1.pending(row["pvs1_evaluation_id"], context.run_dir)
    except ValueError:
        previous = saved_classification.latest(context.run_dir, context.identity, resolve_evidence=False)
        previous_assessment = (previous or {}).get("assessment", {})
        snapshot = previous_assessment.get("automatic_pvs1")
        keys = ("code", "strength", "origin", "pvs1_evaluation_id")
        if not snapshot or not any(all(item.get(key) == row.get(key) for key in keys) for item in previous_assessment["criteria"]):
            raise ValueError("Valutazione automatica scaduta: ricarica la variante")
        evidence = dict(identity=previous["identity"], signature=previous["signature"], snapshot=snapshot)
    if (evidence["identity"] != context.identity or saved_pvs1.needs_review(evidence, context.signature)
            or evidence["snapshot"]["result"].get("applied_strength") != row["strength"]):
        raise ValueError("Il PVS1 automatico è cambiato: ricarica la variante")
    assessment["automatic_pvs1"] = evidence["snapshot"]
    flag_applied_pvs1_review(assessment, evidence["snapshot"]["result"])


def _worksheet_pvs1_needs_review(context, record):
    assessment = record["assessment"]
    snapshot = assessment.get("automatic_pvs1")
    if snapshot and saved_pvs1.needs_review(dict(signature=record["signature"], snapshot=snapshot), context.signature):
        return True
    imported = next((row for row in assessment["criteria"] if row.get("origin") == "PVS1_SAVED"), None)
    if not imported:
        return False
    pvs1 = context.pvs1
    return not pvs1 or pvs1["needs_review"] or pvs1["revision"] != imported["pvs1_revision"]


def _verify_population(context, row, assessment):
    evaluated = assessment.get("population_evidence")
    if evaluated is None:
        evaluated = population_evaluation(context.identity, run_dir=context.run_dir)
    keys = ("code", "strength", "origin", "population_evidence_id")
    if not any(all(candidate.get(key) == row.get(key) for key in keys) for candidate in evaluated["criteria"]):
        raise ValueError("Le frequenze o le soglie sono cambiate: rivaluta i criteri prima di salvare")
    conflicts = acmg_population.context_conflicts(evaluated, assessment["criteria"])
    if conflicts:
        raise ValueError("; ".join(conflicts.values()))
    assessment["population_evidence"] = evaluated


AUTOMATIC_EVALUATORS = (
    AutomaticEvaluator(_PVS1_CODES, prepare=_prepare_pvs1, needs_review=_worksheet_pvs1_needs_review, origins=(
        CriterionOrigin("PVS1_SAVED", "pvs1_revision", "Revisione PVS1 non valida", _verify_saved_pvs1),
        CriterionOrigin("PVS1_AUTO", "pvs1_evaluation_id", "Valutazione PVS1 automatica non valida", _verify_automatic_pvs1, hex_length=32),
    )),
    AutomaticEvaluator(acmg_population_rules.CODES, reader=_population_reader,
                       needs_review=lambda context, record: population_needs_review(record, context.identity, run_dir=context.run_dir), origins=(
        CriterionOrigin("POPULATION_EVALUATED", "population_evidence_id", "Valutazione delle frequenze non valida", _verify_population, hex_length=64),
    )),
)


@contextmanager
def automatic_view(run_dir, identities):
    """Share evidence reads and store results once per detail or table batch."""
    identities = tuple(identities)

    with evaluator_results(run_dir, identities) as results:
        readers = [(evaluator.codes, evaluator.reader(identities, results=results))
                   for evaluator in AUTOMATIC_EVALUATORS if evaluator.reader]

        def apply(result):
            outcomes = []
            for codes, read in readers:
                try:
                    outcome = read(result["identity"])
                except (KeyError, ValueError, TypeError, OSError, sqlite3.Error) as exc:
                    warning = f"{', '.join(codes)} non valutabile: {exc}"
                    outcome = classification.AutomaticOutcome(None, {}, requires_review=True, warnings=(warning,))
                outcomes.append((codes, outcome))
            return classification.combine_automatic(result, outcomes)

        yield apply


def saved_selection(payload, database, record, *, choice=None):
    """Exact indexed selection, with no ClinVar enrichment or sequence analysis."""
    with variant_store.connect(database) as db:
        row = db.execute(
            "SELECT s.sample_key, v.reference_build, v.chromosome, v.position, v.reference, v.alternate, "
            "v.metadata_json AS variant_metadata, an.*, ar.resources_json "
            "FROM samples s JOIN analyses a ON a.sample_id=s.id JOIN calls c ON c.analysis_id=a.id "
            "JOIN variants v ON v.id=c.variant_id JOIN annotations an ON an.variant_id=v.id "
            "JOIN annotation_releases ar ON ar.id=an.release_id "
            "WHERE s.id=? AND v.id=? AND an.id=? AND an.transcript=? LIMIT 1",
            (int(payload["sample_id"]), int(payload["variant_id"]), int(payload["annotation_id"]), payload["transcript"]),
        ).fetchone()
    if row is None:
        raise ValueError("Selezione PVS1 non disponibile: ricarica la variante")
    annotation = {**dict(row), "metadata": json.loads(row["metadata_json"])}
    selected = {}
    if payload.get("context_id"):
        # Read-only lookup uses the already displayed context. Only the normal
        # evaluator can create save tickets, after validating the full catalog.
        selected = choice["context"] if choice else payload.get("interpretation_context")
        if not isinstance(selected, dict):
            raise ValueError("Contesto strutturato PVS1 mancante")
        if not isinstance(selected.get("gene"), dict) or not isinstance(selected.get("disease"), dict):
            raise ValueError("Identificativi del contesto PVS1 mancanti")
        gene, disease = selected.get("gene", {}).get("identifier"), selected.get("disease", {}).get("identifier")
        expected = "context-" + digest({"annotation_id": annotation["id"], "gene": gene, "disease": disease})["value"][:24]
        modes = selected.get("inheritance_modes", [])
        if (not acmg_context.identifier(gene) or not acmg_context.identifier(disease)
                or not isinstance(modes, list) or any(not isinstance(mode, str) for mode in modes)
                or expected != payload["context_id"]):
            raise ValueError("Il contesto PVS1 non corrisponde alla selezione")
    stored_context = annotation["metadata"].get("pvs1_input", {}).get("disease_context", {})
    genes = acmg_context.annotation_genes(annotation)
    hgnc = [gene for gene in genes if gene.startswith("HGNC:")]
    fields = annotation["metadata"].get("fields", {})
    assembly = {"hg19": "GRCh37", "hg38": "GRCh38", "grch37": "GRCh37", "grch38": "GRCh38"}.get(
        row["reference_build"].lower(), row["reference_build"])
    identity = dict(sample=row["sample_key"], assembly=assembly, chromosome=primary_chromosome(row["chromosome"]),
                    position=row["position"], reference=row["reference"], alternate=row["alternate"],
                    transcript=row["transcript"], gene=selected.get("gene", {}).get("identifier")
                    or (hgnc[0] if len(hgnc) == 1 else fields.get("Gene") or row["gene"]),
                    disease=selected.get("disease", {}).get("identifier") or stored_context.get("disease"),
                    inheritance=selected.get("inheritance_modes") or ([stored_context["inheritance"]] if stored_context.get("inheritance") else []))
    from pvs1.molecular import VERSION as molecular_version
    from pvs1.impact import VERSION as impact_version
    from helper_next.core.acmg_splice import VERSION as splice_version
    from helper_next.core.acmg_mechanism_assessment import RULES_VERSION as mechanism_version
    from helper_next.core.acmg_reference import reference_record
    reference, config = reference_record(assembly, record)
    candidates = [reference.get("run_config", {}).get("reference_fasta")]
    tools = reference.get("tools_config", {})
    if isinstance(tools.get(assembly), dict):
        candidates.append(tools[assembly].get("fasta"))
    reference_files = saved_pvs1.file_states([path for fasta in candidates if fasta for path in (str(fasta), str(fasta) + ".fai")])
    signature = digest([identity, annotation["metadata"], automatic_store.biological_metadata(row["variant_metadata"]), row["resources_json"],
                        row["consequence"], row["hgvsc"], row["hgvsp"],
                        selected, automatic_store.gene_revision(row["gene"], identity["gene"] or ""),
                        config, reference.get("run_config", {}).get("reference_version"), reference_files,
                        RULESET_VERSION, molecular_version, impact_version, splice_version, mechanism_version])["value"]
    return record["run_dir"], identity, signature


def classification_summaries(payload, database, run_dir):
    """One indexed read of current heads for the visible sample/allele."""
    with variant_store.connect(database) as db:
        row = db.execute("SELECT s.sample_key,v.* FROM samples s JOIN analyses a ON a.sample_id=s.id "
                         "JOIN calls c ON c.analysis_id=a.id JOIN variants v ON v.id=c.variant_id "
                         "WHERE s.id=? AND v.id=? LIMIT 1", (int(payload["sample_id"]), int(payload["variant_id"]))).fetchone()
    if row is None:
        raise ValueError("Variante non disponibile per questo campione")
    assembly = {"hg19": "GRCh37", "hg38": "GRCh38", "grch37": "GRCh37", "grch38": "GRCh38"}.get(row["reference_build"].lower(), row["reference_build"])
    identity = dict(sample=row["sample_key"], assembly=assembly, chromosome=primary_chromosome(row["chromosome"]),
                    position=row["position"], reference=row["reference"], alternate=row["alternate"])
    return {"items": saved_classification.summaries(run_dir, identity)}


def _downstream_stop_reason(codon, predicted_length, reference_length, *, reaches_utr):
    reason = f"La variante sposta lo stop al codone {codon}, dopo lo stop normale."
    if reaches_utr:
        reason += " La traduzione prosegue nella regione 3′ UTR."
    return (reason + f" La proteina predetta è di {predicted_length} aa (riferimento {reference_length} aa)."
            " Per questo frameshift, PVS1 richiede uno stop anticipato.")


def _pvs1_result_for_display(result, snapshot):
    """Update the wording of older evaluations without changing their evidence."""
    old_reason = "PTC sul prodotto risultante non determinato, non documentato o incoerente con la sequenza."
    if old_reason not in (result.get("reason") or ""):
        return result
    molecular = (snapshot or {}).get("molecular") or {}
    predicted = molecular.get("predicted_protein_length")
    reference = molecular.get("reference_protein_length")
    downstream_stop = (molecular.get("consequence") == "frameshift_variant"
                       and molecular.get("basis") == "PREDICTED" and molecular.get("frame") == "OUT_OF_FRAME"
                       and molecular.get("ptc") is None and type(predicted) is int and type(reference) is int
                       and predicted > reference > 0)
    # A completed translation records residues before its first stop.
    reason = (_downstream_stop_reason(predicted + 1, predicted, reference, reaches_utr=True) if downstream_stop
              else "I dati disponibili non permettono di confermare uno stop prematuro.")
    updated = dict(result, reason=result["reason"].replace(old_reason, reason))
    if result.get("missing_data") is not None:
        updated["missing_data"] = [reason if item == old_reason else item for item in result["missing_data"]
                                   if item != old_reason or not downstream_stop]
    return updated


def classification_pvs1(run_dir, identity, signature):
    record = saved_pvs1.latest(run_dir, identity)
    if not record:
        return None
    result = _pvs1_result_for_display(record["snapshot"]["result"], record["snapshot"])
    return dict(revision=record["revision"], strength=result.get("applied_strength"), status=result.get("status"),
                reason=result.get("reason"),
                manual=bool(record["snapshot"].get("strength_override")),
                requires_review=result.get("requires_review", False),
                needs_review=saved_pvs1.needs_review(record, signature))


def flag_applied_pvs1_review(assessment, result):
    if result.get("requires_review"):
        assessment["requires_review"] = True
        warning = "PVS1 applicato · da rivalutare. " + (result.get("reason") or "")
        if warning not in assessment["warnings"]:
            assessment["warnings"].append(warning)


def population_evaluation(identity, *, run_dir=None, fetch=False):
    if run_dir is None:
        return PopulationReader().evaluate(identity, fetch=fetch)
    with evaluator_results(run_dir, [identity]) as results:
        return PopulationReader(results=results).evaluate(identity, fetch=fetch)


def population_needs_review(record, identity, *, run_dir=None):
    previous = record["assessment"].get("population_evidence")
    if not previous:
        return False
    try:
        if not acmg_evidence_store.available(acmg_evidence_store.references(record["assessment"])):
            return True
        return previous.get("evidence_id") != population_evaluation(identity, run_dir=run_dir)["evidence_id"]
    except (OSError, ValueError, TypeError, sqlite3.Error):
        return True


def _strength_override(result, strength):
    """Apply a user selection without rewriting the automatic assessment."""
    if strength is None:
        return result, None
    if not isinstance(strength, str) or strength not in MANUAL_STRENGTHS:
        raise ValueError("Strength manuale non valida")
    applied = None if strength == "NONE" else strength
    selection = {"strength": strength, "automatic_status": result.status,
                 "automatic_applied_strength": result.applied_strength}
    trace = json.dumps({"id": "manual_strength", "description": "Strength scelta manualmente",
                        "rule": "USER_OVERRIDE", "status": "MANUAL",
                        "value": {"calculated_strength": result.calculated_strength,
                                  "automatic_applied_strength": result.applied_strength, "applied_strength": applied},
                        "source": ["HELPER Calculator: selezione manuale dell'utente"],
                        "reason": "La scelta manuale modifica soltanto la strength applicata; la valutazione automatica è conservata."},
                       ensure_ascii=False)
    warning = "Strength scelta manualmente: " + ("PVS1 non applicato." if applied is None else applied + ".")
    return replace(result, applied_strength=applied, warnings=[*result.warnings, warning],
                   decision_trace=[*result.decision_trace, trace]), selection


def pvs1_override(response, strength):
    if strength is None:
        return response
    result, override = _strength_override(PVS1Result(**response["result"]), strength)
    return {**response, "result": asdict(result), "strength_override": override}


def prepare_pvs1_input(detail, annotation, choice=None):
    """Adapt raw indexed fields; preserve unknown biology and exact selection."""
    fields = annotation.get("metadata", {}).get("fields", {})
    source = "HELPER indexed annotation {}:{}; {}".format(
        annotation.get("release_id", ""), annotation.get("id", ""), annotation.get("release_key", annotation.get("annotator", "ANN/CSQ")))
    assembly = {"hg19": "GRCh37", "grch37": "GRCh37", "hg38": "GRCh38", "grch38": "GRCh38"}.get(
        str(detail["reference_build"]).lower(), detail["reference_build"])
    gene = fields.get("Gene") or annotation.get("gene") or "UNKNOWN"
    variant = dict(assembly=assembly, contig=detail["chromosome"], position=detail["position"],
                   reference_allele=detail["reference"], alternate_allele=detail["alternate"],
                   consequence=annotation.get("consequence") or "UNKNOWN", coordinate_system="genomic_1_based",
                   source_refs={"consequence": [source], "position": [source]})
    context = {"gene": gene, "molecular_mechanism": "UNKNOWN", "confidence": "UNKNOWN"}
    if choice:
        selected = choice["context"]
        origin = choice.get("origin", {})
        citation = "HELPER association {}|{}|{}".format(choice["id"], origin.get("source"), origin.get("source_version"))
        modes = selected.get("inheritance_modes", [])
        context.update(disease=selected["disease"]["identifier"], inheritance=modes[0] if len(modes) == 1 else None,
                       scope="DISEASE_SPECIFIC", source_refs={key: [citation] for key in ("disease", "inheritance", "scope")})
    tx = {"accession": annotation["transcript"], "source_refs": {"accession": [source]}}
    stored = annotation.get("metadata", {}).get("pvs1_input")
    sample = None
    if stored is not None:
        sample = PVS1Input(**stored)
        identity = ("assembly", "contig", "position", "reference_allele", "alternate_allele", "consequence")
        if any(sample.variant[k] != variant[k] for k in identity) or (sample.transcript or {}).get("accession") != tx["accession"]:
            raise ValueError("Existing PVS1 input does not match the selected allele/transcript")
        if sample.disease_context["gene"] != gene or (choice and sample.disease_context.get("disease") != context["disease"]):
            raise ValueError("Existing PVS1 input does not match the selected gene/disease")
        if choice and context.get("inheritance") and sample.disease_context.get("inheritance") != context["inheritance"]:
            raise ValueError("Existing PVS1 input does not match the selected inheritance")
        if not choice:
            return sample, "EXISTING_PVS1_INPUT", [], None
    assessment = None
    warnings = ["VEP non documenta automaticamente meccanismo LoF, rilevanza dell'esone, tolleranza o rescue; il meccanismo è valutato dalle fonti locali nel contesto selezionato."]
    if choice:
        mechanism_fields, assessment, mechanism_warnings = resolve_pvs1_mechanism(choice)
        sources = mechanism_fields.pop("source_refs", {})
        # The mechanism's scope does not replace the selected association's scope.
        if "scope" in mechanism_fields:
            mechanism_fields["mechanism_scope"] = mechanism_fields.pop("scope")
        if "scope" in sources:
            sources["mechanism_scope"] = sources.pop("scope")
        context.update(mechanism_fields)
        for key, citations in sources.items():
            context["source_refs"].setdefault(key, []).extend(citations)
        warnings.extend(mechanism_warnings)
    if sample is None:
        sample = PVS1Input(variant=variant, disease_context=context, transcript=tx)
    else:
        # Preserve the supplied molecular evidence, while assessing the newly
        # selected context rather than reusing a stored biological conclusion.
        sample.disease_context = context
    if choice and context["molecular_mechanism"] == "UNKNOWN":
        unscoped = choice.get("origin", {}).get("unscoped_g2p_records", [])
        if unscoped:
            warnings.append("Record G2P " + ", ".join(r["id"] for r in unscoped)
                            + " privi di identificativo di malattia nella cache: non attribuiti automaticamente al contesto selezionato.")
    return sample, "EXISTING_PVS1_INPUT" if stored is not None else "ANNOTATION_ONLY", warnings, assessment


def _explain_product_result(result, impact, row):
    """Use the selected transcript's reconstruction to explain the product check."""
    if not row:
        return
    for index, raw in enumerate(result.decision_trace):
        requirement = json.loads(raw)
        if requirement["id"] == "product":
            break
    else:
        return
    generic = requirement["reason"]
    if generic not in result.missing_data:
        return

    resolution = row["product_resolution"]
    translation = (row.get("calculation") or {}).get("translation") or {}
    if (impact["release_verified"] and row.get("pvs1_input")
            and resolution["method"] == "ALTERED_FRAME_TRANSLATION"
            and translation.get("stop_kind") == "DOWNSTREAM_STOP"):
        reason = _downstream_stop_reason(row["termination_codon"], row["predicted_protein_length"],
                                         row["reference_protein_length"], reaches_utr=row["extends_into_utr"])
        result.missing_data.remove(generic)
        requirement["status"] = "FAIL"
    elif impact["release_verified"] and "INITIATION_UNRESOLVED" in resolution["reason_codes"]:
        if row.get("splice_analysis"):
            reason = "Lo scenario di splicing rimuove il codone di inizio. L’avvio alternativo della traduzione è da verificare."
        else:
            reason = "La variante interessa il codone di inizio. L’avvio alternativo della traduzione è da verificare."
        result.missing_data = [reason if item == generic else item for item in result.missing_data]
    elif (impact["release_verified"] and resolution["method"] == "ALTERED_FRAME_TRANSLATION"
          and translation.get("translated_prefix") and "TERMINATION_UNRESOLVED" in resolution["reason_codes"]):
        reason = "Nella sequenza disponibile non è stato trovato il nuovo codone di stop."
        result.missing_data = [reason if item == generic else item for item in result.missing_data]
    elif generic.startswith(("Manca un prodotto molecolare determinato.", "Manca un evento splice completo esplicito")):
        reasons = list(row["missing_data"])
        if not impact["release_verified"]:
            reasons.append("Release dell'annotazione non verificata: il prodotto non può essere trasferito a PVS1.")
        if not reasons:
            return
        reason = generic + " " + "; ".join(dict.fromkeys(reasons))
        result.missing_data = [reason if item == generic else item for item in result.missing_data]
    else:
        return
    result.reason = result.reason.replace(generic, reason)
    requirement.update(reason=reason, value=resolution)
    result.decision_trace[index] = json.dumps(requirement, ensure_ascii=False)


def _apply_provisional_pvs1(sample, result, row, *, release_verified):
    """Apply Supporting as a worksheet policy when LoF is plausible and unresolved."""
    row = row or {}
    resolution = row.get("product_resolution") or {}
    codes = set(resolution.get("reason_codes") or [])
    boundary_deletion = "CANONICAL_BOUNDARY_DELETION" in codes
    conditional_skip = boundary_deletion and resolution.get("method") == "CANONICAL_SPLICE_SCENARIO"
    if boundary_deletion and not release_verified:
        return
    if result.status not in {"NOT_EVALUABLE", "REQUIRES_REVIEW"} and not (conditional_skip and result.status == "ACTIVE"):
        return
    terms = set(sample.variant["consequence"].replace(",", "&").split("&"))
    if not terms & _PVS1_PREDICTED_CONSEQUENCES:
        return
    checks = {check["id"]: check for check in map(json.loads, result.decision_trace)}
    if any(checks[key]["status"] != "PASS" for key in ("policy", "input", "context", "mechanism")):
        return
    start_loss = "start_lost" in terms and not terms & {
        "stop_gained", "frameshift_variant", "transcript_ablation", "transcript_amplification", "exon_loss_variant", "copy_number_change",
    }
    if (checks["consequence"]["status"] != "PASS" and not start_loss) or checks["product"]["status"] == "FAIL":
        return
    if codes & {"NO_PREMATURE_STOP", "CONSEQUENCE_CONFLICT", "ANNOTATED_STOP_CONFLICT", "REFERENCE_INVALID", "ALLELE_MAPPING_FAILED"}:
        return
    if row.get("protein_impact_percent") == 0 and row.get("ptc_mrna_position") is None:
        return
    splice = row.get("splice_analysis") or {}
    site = splice.get("site") or {}
    if site.get("altered_motif") in ({"GT", "GC"} if site.get("type") == "DONOR" else {"AG"}):
        return

    if boundary_deletion:
        kind = "donatore" if site["type"] == "DONOR" else "accettore"
        summary = f"La delezione rimuove il sito {kind} canonico dell’esone {site['exon']}."
        if conditional_skip:
            scenario = splice["scenarios"][0]
            frame = "conserva il frame" if scenario["frame_effect"] == "IN_FRAME" else "altera il frame"
            result.reason = f"{summary} Il salto completo dell’esone è uno scenario predetto e {frame}. Il prodotto RNA e la forza del criterio sono da rivalutare."
        else:
            result.reason = f"{summary} {result.reason}"
    elif start_loss:
        result.reason = "La variante interessa il codone di inizio. L’avvio alternativo della traduzione è da verificare."
    result.status = "REQUIRES_REVIEW"
    result.applied_strength = "SUPPORTING"
    result.requires_review = True
    warning = "PVS1 Supporting provvisorio (+1 punto). Rivalutare la forza applicata prima di confermare il criterio."
    result.warnings.append(warning)
    result.decision_trace.append(json.dumps(dict(
        id="provisional_strength", status="REQUIRES_REVIEW", description="Forza PVS1 provvisoria",
        value={"applied_strength": "SUPPORTING", "points": 1}, rule="HELPER_WORKSHEET_POLICY",
        source=["HELPER PVS1 · policy provvisoria della scheda"], reason=warning), ensure_ascii=False))


def pvs1_response(sample, origin, warnings, assessment, impact, *, policy="STANDARD", strength=None):
    selected_impact = next((row for row in (impact or {}).get("transcripts", []) if row.get("selected")), None)
    if impact:
        warnings.extend(impact["warnings"])
    if selected_impact:
        warnings.extend(selected_impact["warnings"] + selected_impact["missing_data"])
    if selected_impact and selected_impact.get("pvs1_input") and impact["release_verified"]:
        technical = selected_impact["pvs1_input"]
        sources = {**(sample.transcript.get("source_refs") or {}), **technical["transcript"]["source_refs"]}
        sample.transcript = {**sample.transcript, **technical["transcript"], "source_refs": sources}
        sample.molecular_effect = technical["molecular_effect"]
        if (selected_impact.get("splice_analysis", {}).get("site") or {}).get("prediction_only"):
            # Keep the indexed annotation intact; the derived RNA hypothesis
            # supplies its own consequence and source on this calculation.
            sample.variant["consequence"] = selected_impact["consequence"]
            references = sample.variant.setdefault("source_refs", {})
            references["consequence"] = [*references.get("consequence", []),
                selected_impact["provenance"]["splice_scenario"]]
        origin = "TRANSCRIPT_MOLECULAR_ANALYSIS"
    result = calculate_pvs1(sample, policy=policy)
    _explain_product_result(result, impact, selected_impact)
    _apply_provisional_pvs1(sample, result, selected_impact, release_verified=bool((impact or {}).get("release_verified")))
    result.warnings.extend(warnings)
    result, override = _strength_override(result, strength)
    response = {"criterion": "PVS1", "input": asdict(sample), "result": asdict(result), "molecular_origin": origin,
                "molecular_impact": impact, "mechanism_assessment": assessment}
    if override is not None:
        response["strength_override"] = override
    return response
