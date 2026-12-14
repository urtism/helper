"""HTTP endpoints for ACMG interpretation and saved worksheets."""
import sqlite3

from fastapi import APIRouter, Body, HTTPException

from helper_next.api.variants import _entry, _entry_database
from helper_next.core import acmg_classification as classification
from helper_next.core import acmg_classification_store as saved_classification
from helper_next.core import acmg_context, acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population
from helper_next.core import acmg_population_preferences
from helper_next.core import acmg_population_reviews
from helper_next.core import acmg_population_rules
from helper_next.core import acmg_pvs1_store as saved_pvs1
from helper_variants import query, store as variant_store


router = APIRouter(prefix="/api/acmg-calculator", tags=["new ACMG Calculator"])


def _saved_selection(payload, *, choice=None):
    entry = _entry(payload["run_id"])
    return acmg_evaluation.saved_selection(payload, _entry_database(entry), entry["record"], choice=choice)


@router.post("/pvs1/saved")
def saved_evaluation(payload: dict = Body(...)):
    try:
        run_dir = _entry(payload["run_id"])["record"]["run_dir"]
        if not saved_pvs1.path(run_dir).is_file():
            return {"saved": None}
        run_dir, identity, signature = _saved_selection(payload)
        record = saved_pvs1.latest(run_dir, identity)
        return {"saved": record, "needs_review": bool(record and saved_pvs1.needs_review(record, signature))}
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/pvs1/history")
def evaluation_history(payload: dict = Body(...)):
    try:
        run_dir, identity, _ = _saved_selection(payload)
        before = payload.get("before_revision")
        if before is not None and (type(before) is not int or before < 1):
            raise ValueError("Revisione dello storico non valida")
        records = saved_pvs1.history(run_dir, identity, before)
        return {"items": records, "next_before_revision": records[-1]["revision"] if len(records) == 20 else None}
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/pvs1/save")
def save_evaluation(payload: dict = Body(...)):
    try:
        run_dir = _entry(payload["run_id"])["record"]["run_dir"]
        pending = saved_pvs1.pending(payload["evaluation_id"], run_dir)
        _, identity, signature = _saved_selection(pending["selection"])
        if identity != pending["identity"] or saved_pvs1.needs_review(pending, signature):
            raise ValueError("Dati aggiornati: premi Valuta PVS1 prima di salvare")
        record = saved_pvs1.save(run_dir, identity, signature, pending["snapshot"], payload.get("note", ""))
        return {"saved": record, "needs_review": False}
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


def _classification_selection(payload):
    if not payload.get("context_id"):
        raise ValueError("Seleziona un contesto gene–malattia")
    run_dir, identity, signature = _saved_selection(payload)
    modes = identity.get("inheritance", [])
    if not identity.get("disease") or len(modes) != 1 or modes[0] not in {
        "AUTOSOMAL_DOMINANT", "AUTOSOMAL_RECESSIVE", "SEMIDOMINANT", "X_LINKED", "X_LINKED_DOMINANT", "X_LINKED_RECESSIVE", "Y_LINKED", "MITOCHONDRIAL"
    }:
        raise ValueError("Seleziona una malattia e una modalità di ereditarietà")
    with variant_store.connect(_entry_database(_entry(payload["run_id"]))) as db:
        row = db.execute("SELECT consequence FROM annotations WHERE id=?", (int(payload["annotation_id"]),)).fetchone()
    splice = "splice" in (row["consequence"] or "").lower()
    return run_dir, identity, signature, splice


@router.post("/classification/population/evaluate")
def evaluate_population(payload: dict = Body(...)):
    try:
        _, identity, _, _ = _classification_selection(payload)
        result = acmg_evaluation.population_evaluation(identity, fetch=payload.get("fetch_population") is True)
        from helper_next.core.acmg_population_evaluability import build as population_evaluability
        from helper_next.core.acmg_population_chart import build as population_chart
        result["evaluability"] = population_evaluability(result)
        result["frequency_chart"] = population_chart(result)
        if payload.get("include_evidence") is False:
            # Compact counts from the dataset actually used by this specification.
            dataset = result["dataset"]
            selected = result["evidence"] if "historical_sources" in result else {dataset: result["evidence"].get(dataset) or {}}
            result = {**result, "evidence_summary": {name: {key: row.get(key) for key in (
                "presence", "filters", "flags", "af", "ac", "an", "ac_hom", "ac_hemi", "grpmax_faf95", "grpmax_faf95_population", "coverage", "release", "subset")}
                for name, row in selected.items()}}
            result.pop("evidence")
        result["threshold_settings"] = acmg_population_rules.threshold_settings(identity, result["profile"])
        result["founder_settings"] = acmg_population_reviews.settings(identity, result["profile"])
        result["population_policy"] = acmg_population_rules.policy_summary(identity, result["profile"]) if result["profile"] else None
        return result
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/population/thresholds/save")
def save_population_thresholds(payload: dict = Body(...)):
    return _edit_population_thresholds(payload, reset=False)


@router.post("/classification/population/founder/save")
def save_population_founder_review(payload: dict = Body(...)):
    try:
        _, identity, _, _ = _classification_selection(payload)
        profile = acmg_population_rules.select(identity)
        acmg_population_reviews.save(identity, profile, state=payload.get("state"),
            reference=payload.get("review_reference", ""), note=payload.get("review_note", ""),
            expected_revision=payload.get("expected_revision"), profile_digest=payload.get("profile_digest"))
        return evaluate_population({**payload, "fetch_population": False})
    except acmg_population_preferences.PreferenceConflict as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/population/thresholds/reset")
def reset_population_thresholds(payload: dict = Body(...)):
    return _edit_population_thresholds(payload, reset=True)


def _edit_population_thresholds(payload, *, reset):
    try:
        _, identity, _, _ = _classification_selection(payload)
        acmg_population_rules.save_thresholds(identity, payload.get("thresholds"),
            expected_revision=payload.get("expected_revision"), profile_digest=payload.get("profile_digest"), reset=reset)
        return evaluate_population({**payload, "fetch_population": False})
    except acmg_population_preferences.PreferenceConflict as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/load")
def load_classification(payload: dict = Body(...)):
    try:
        run_dir, identity, signature, splice = _classification_selection(payload)
        record = saved_classification.latest(run_dir, identity, resolve_evidence=payload.get("include_evidence") is not False)
        pvs1 = acmg_evaluation.classification_pvs1(run_dir, identity, signature)
        stale = bool(record and (record["signature"] != signature or record["assessment"].get("version") != classification.VERSION))
        imported = next((row for row in record["assessment"]["criteria"] if row.get("origin") == "PVS1_SAVED"), None) if record else None
        stale = stale or bool(imported and (not pvs1 or pvs1["needs_review"] or imported["pvs1_revision"] != pvs1["revision"]))
        if record and record["assessment"].get("automatic_pvs1"):
            stale = stale or saved_pvs1.needs_review(dict(signature=record["signature"], snapshot=record["assessment"]["automatic_pvs1"]), signature)
        if record:
            stale = stale or acmg_evaluation.population_needs_review(record, identity)
        return dict(saved=record, needs_review=stale, catalog=classification.catalog(), pvs1=pvs1, splice=splice,
                    signature=signature, model=classification.MODEL, source_url=classification.SOURCE, pm2_source_url=classification.PM2_SOURCE,
                    population_policy=acmg_population_rules.policy_summary(identity))
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/preview")
def preview_classification(payload: dict = Body(...)):
    try:
        assessment = classification.combine(payload.get("criteria", []), splice=payload.get("splice") is True)
        if payload.get("context_id") and any(row["origin"] == "POPULATION_EVALUATED" for row in assessment["criteria"]):
            _, identity, _, _ = _classification_selection(payload)
            conflicts = acmg_population.context_conflicts({"profile": acmg_population_rules.select(identity)}, assessment["criteria"])
            if conflicts:
                assessment.update(requires_review=True, classification="VUS", label=classification.CLASSES["VUS"])
                assessment["warnings"].extend(conflicts.values())
        return assessment
    except (ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))


@router.post("/classification/save")
def save_classification(payload: dict = Body(...)):
    try:
        run_dir, identity, signature, splice = _classification_selection(payload)
        if payload.get("signature") != signature:
            raise ValueError("Dati aggiornati: riapri la scheda prima di salvare")
        assessment = classification.combine(payload.get("criteria", []), splice=splice)
        population = None
        for row in assessment["criteria"]:
            if row["origin"] == "PVS1_SAVED":
                pvs1 = acmg_evaluation.classification_pvs1(run_dir, identity, signature)
                if not pvs1 or pvs1["needs_review"] or pvs1["revision"] != row["pvs1_revision"] or pvs1["strength"] != row["strength"]:
                    raise ValueError("Il PVS1 importato è cambiato: riapri la scheda e controlla il criterio")
                acmg_evaluation.flag_applied_pvs1_review(assessment, pvs1)
            elif row["origin"] == "PVS1_AUTO":
                try:
                    evidence = saved_pvs1.pending(row["pvs1_evaluation_id"], run_dir)
                except ValueError:
                    previous = saved_classification.latest(run_dir, identity)
                    previous_row = next((item for item in (previous or {}).get("assessment", {}).get("criteria", [])
                                         if all(item.get(key) == row.get(key) for key in ("code", "strength", "origin", "pvs1_evaluation_id"))), None)
                    if not previous_row or not previous["assessment"].get("automatic_pvs1"):
                        raise ValueError("Valutazione automatica scaduta: ricarica la variante")
                    evidence = dict(identity=previous["identity"], signature=previous["signature"], snapshot=previous["assessment"]["automatic_pvs1"])
                if (evidence["identity"] != identity or saved_pvs1.needs_review(evidence, signature)
                        or evidence["snapshot"]["result"].get("applied_strength") != row["strength"]):
                    raise ValueError("Il PVS1 automatico è cambiato: ricarica la variante")
                assessment["automatic_pvs1"] = evidence["snapshot"]
                acmg_evaluation.flag_applied_pvs1_review(assessment, evidence["snapshot"]["result"])
            elif row["origin"] == "POPULATION_EVALUATED":
                if population is None:
                    population = acmg_evaluation.population_evaluation(identity)
                if not any(all(candidate.get(key) == row.get(key) for key in (
                        "code", "strength", "origin", "population_evidence_id")) for candidate in population["criteria"]):
                    raise ValueError("Le frequenze o le soglie sono cambiate: rivaluta i criteri prima di salvare")
                assessment["population_evidence"] = population
        if population:
            conflicts = acmg_population.context_conflicts(population, assessment["criteria"])
            if conflicts:
                raise ValueError("; ".join(conflicts.values()))
        record = saved_classification.save(run_dir, identity, signature, assessment, payload.get("note", ""), payload.get("expected_revision", 0),
                                           resolve_evidence=payload.get("include_evidence") is not False)
        return dict(saved=record, needs_review=False)
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/summaries")
def classification_summaries(payload: dict = Body(...)):
    try:
        entry = _entry(payload["run_id"])
        return acmg_evaluation.classification_summaries(payload, _entry_database(entry), entry["record"]["run_dir"])
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/classification/automatic")
def automatic_classification(payload: dict = Body(...)):
    try:
        return acmg_evaluation.evaluate_automatic(payload, _entry(payload["run_id"]))
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


def _selected_annotation(payload):
    entry = _entry(payload["run_id"])
    detail = query.variant_detail(_entry_database(entry), int(payload["sample_id"]), int(payload["variant_id"]))
    if detail is None:
        raise HTTPException(status_code=404, detail="Variant not found for this sample")
    annotations = [a for a in detail["annotations"] if a.get("id") == payload.get("annotation_id")
                   and a.get("transcript") == payload.get("transcript")]
    if len(annotations) != 1:
        raise ValueError("Select one exact HELPER transcript annotation for this allele")
    return detail, annotations[0]


def _public_impact(impact):
    if impact:
        for row in impact["transcripts"]:
            row.pop("pvs1_input", None)
    return impact


@router.post("/molecular-impact")
def evaluate_molecular_impact(payload: dict = Body(...)):
    """Optional gene-wide comparison, independent of disease and PVS1 strength."""
    try:
        detail, annotation = _selected_annotation(payload)
        return _public_impact(acmg_molecular_impact.analyze_transcripts(detail, annotation, record=_entry(payload["run_id"]).get("record")))
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.post("/pvs1")
def evaluate_pvs1(payload: dict = Body(...)):
    try:
        strength = payload.get("strength_override")
        if strength is not None and (not isinstance(strength, str) or strength not in acmg_evaluation.MANUAL_STRENGTHS):
            raise ValueError("Strength manuale non valida")
        detail, annotation = _selected_annotation(payload)
        save_context = None
        persistence_error = None
        choice = None
        if payload.get("context_id"):
            selected, choice = acmg_context.select(acmg_context.build(detail), annotation["id"], annotation["transcript"], payload["context_id"],
                                                  inheritance=payload.get("inheritance", ""))
            if payload.get("inheritance"):
                choice = {**choice, "context": selected}
        if payload.get("prepare_save") is True:
            try:
                save_context = _saved_selection(payload, choice=choice)
            except (OSError, sqlite3.Error, ValueError, KeyError) as exc:
                persistence_error = str(exc)
        sample, origin, warnings, assessment = acmg_evaluation.prepare_pvs1_input(detail, annotation, choice)
        # A supplied RNA/product input is already explicit evidence; do not
        # fetch references or overwrite it with a reference-splicing prediction.
        impact = None if origin == "EXISTING_PVS1_INPUT" else acmg_molecular_impact.analyze_transcripts(
            detail, annotation, selected_only=True,
            record=_entry(payload["run_id"]).get("record") if payload.get("run_id") else None)
        response = acmg_evaluation.pvs1_response(sample, origin, warnings, assessment, impact, policy=payload.get("policy", "STANDARD"), strength=strength)
        response["molecular_impact"] = _public_impact(impact)
        if save_context:
            try:
                run_dir, identity, signature = save_context
                snapshot = saved_pvs1.compact_snapshot(response, annotation)
                selection = {key: payload.get(key) for key in ("run_id", "sample_id", "variant_id", "annotation_id", "transcript", "context_id")}
                selection["interpretation_context"] = choice["context"] if choice else None
                response["evaluation_id"] = saved_pvs1.remember(run_dir, selection, identity, signature, snapshot)
                response["evaluation_signature"] = signature
            except ValueError as exc:
                persistence_error = str(exc)
        if persistence_error:
            response["persistence_error"] = persistence_error
        return response
    except (KeyError, ValueError, TypeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    except (OSError, sqlite3.Error) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
