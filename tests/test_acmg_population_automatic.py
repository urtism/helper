"""Synthetic policies only: fresh run-wide frequencies without repeating PVS1."""
import copy
import sqlite3

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation
from helper_next.core import acmg_automatic_store as automatic_saved
from helper_next.core.acmg_classification import AutomaticOutcome
from helper_next.core import acmg_classification_store as worksheets
from helper_next.core.acmg_population_automatic import PopulationReader
from test_acmg_automatic import automatic
from test_acmg_population import packet, profile
from test_pvs1_store import indexed


@pytest.fixture
def frequencies(automatic, monkeypatch):
    policy, data, reads = profile(), packet(.000002, 0), []

    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False, "Automatic classification must never acquire data"
        reads.append(identity.copy())
        return copy.deepcopy(data)

    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(api.acmg_population_rules, "select", lambda identity: (
        copy.deepcopy(policy) if identity["disease"] == policy["disease"] else None))
    return automatic, policy, data, reads


def by_disease(result):
    return {item["identity"]["disease"]: item for item in result["automatic"]}


def test_automatic_rarity_is_context_specific_compact_and_reuses_molecular_cache(frequencies):
    case, policy, data, reads = frequencies
    first = by_disease(api.automatic_classification(case["payload"]))
    assessment = first["MONDO:1"]["assessment"]
    assert assessment["total_points"] == 9
    assert [row["code"] for row in assessment["criteria"]] == ["PVS1", "PM2"]
    assert assessment["criteria"][1]["origin"] == "POPULATION_EVALUATED"
    assert first["MONDO:1"]["population"]["profile_id"] == policy["id"]
    assert "evidence" not in first["MONDO:1"]["population"]
    assert first["MONDO:2"]["assessment"]["classification"] == "NOT_EVALUATED"
    assert len(reads) == 1  # One exact-allele cache read across disease contexts.
    case["analyses"].clear(); case["evaluations"].clear()
    data["data"]["datasets"] = packet(.002, .0005)["data"]["datasets"]
    updated = by_disease(api.automatic_classification(case["payload"]))
    assert updated["MONDO:1"]["assessment"]["total_points"] == 8
    assert not case["analyses"] and not case["evaluations"]
    assert len(reads) == 2
    with sqlite3.connect(automatic_saved.pvs1.path(case["run_dir"])) as db:
        for (payload,) in db.execute("SELECT result_json FROM automatic_classifications"):
            assert "POPULATION_EVALUATED" not in payload  # Molecular cache stays independent.


def test_population_outcomes_survive_requests_and_refresh_only_changed_inputs(frequencies, monkeypatch):
    case, policy, data, _ = frequencies
    evaluated = []
    evaluate = acmg_evaluation.acmg_population.evaluate

    def counted(identity, *args, **kwargs):
        evaluated.append(identity["disease"])
        return evaluate(identity, *args, **kwargs)

    monkeypatch.setattr(acmg_evaluation.acmg_population, "evaluate", counted)
    first = by_disease(api.automatic_classification(case["payload"]))
    identity = first["MONDO:1"]["identity"]
    variant = worksheets.variant_key(identity)
    assert sorted(evaluated) == ["MONDO:1", "MONDO:2"]
    with sqlite3.connect(automatic_saved.pvs1.path(case["run_dir"])) as db:
        assert db.execute("SELECT COUNT(*) FROM evaluator_results").fetchone()[0] == 2
    evaluated.clear()
    case["evaluations"].clear()
    data["data"]["retrieved_at"] = "same evidence, later acquisition"

    second = by_disease(api.automatic_classification(case["payload"]))
    assert second["MONDO:1"]["population"] == first["MONDO:1"]["population"]
    summaries = automatic_saved.batch_summaries(case["run_dir"], [identity], case["database"], {variant: 1})
    assert next(row for row in summaries[variant] if row["identity"] == identity)["points"] == 9
    selection = {**case["payload"], "context_id": first["MONDO:1"]["context_id"], "interpretation_context": dict(
        gene={"identifier": identity["gene"]}, disease={"identifier": identity["disease"]},
        inheritance_modes=identity["inheritance"])}
    assert api.evaluate_population(selection)["evidence_id"] == first["MONDO:1"]["population"]["evidence_id"]
    assert not evaluated

    policy["criteria"]["PM2"]["threshold"] = .000001
    updated = by_disease(api.automatic_classification(case["payload"]))
    assert updated["MONDO:1"]["assessment"]["total_points"] == 8
    assert evaluated == ["MONDO:1"]
    assert not case["evaluations"]


def test_temporary_population_error_is_retried(frequencies, monkeypatch):
    case, _, data, _ = frequencies
    data["status"] = "ERROR"
    first = by_disease(api.automatic_classification(case["payload"]))
    assert first["MONDO:1"]["assessment"]["total_points"] == 8
    with sqlite3.connect(automatic_saved.pvs1.path(case["run_dir"])) as db:
        assert not db.execute("SELECT 1 FROM sqlite_master WHERE name='evaluator_results'").fetchone()
    data["status"] = "AVAILABLE"
    assert by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]["assessment"]["total_points"] == 9


def test_lof_annotation_warning_keeps_pm2_without_recomputing_or_changing_pvs1(frequencies):
    case, policy, data, reads = frequencies
    baseline = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    case["analyses"].clear(); case["evaluations"].clear()
    data["data"]["variant_flags"] = ["lc_lof", "lof_flag"]
    result = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    assert result["assessment"]["total_points"] == baseline["assessment"]["total_points"] == 9
    assert [(r["code"], r["strength"]) for r in result["assessment"]["criteria"]] == [
        (r["code"], r["strength"]) for r in baseline["assessment"]["criteria"]]
    assert any("ANNOTAZIONE LoF" in w for w in result["assessment"]["warnings"])
    assert not case["analyses"] and not case["evaluations"]


@pytest.mark.parametrize("region", ["lcr", "segdup"])
def test_region_guard_refreshes_pm2_and_warnings_without_recomputing_pvs1(frequencies, region):
    case, policy, data, reads = frequencies
    baseline = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    case["analyses"].clear(); case["evaluations"].clear()
    data["data"]["variant_flags"] = [region]
    result = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    assert result["assessment"]["total_points"] == 8
    assert [r["code"] for r in result["assessment"]["criteria"]] == ["PVS1"]
    # Each read issues a fresh save ticket; the molecular criterion is reused.
    assert {k:v for k,v in result["assessment"]["criteria"][0].items() if k != "pvs1_evaluation_id"} == {
        k:v for k,v in baseline["assessment"]["criteria"][0].items() if k != "pvs1_evaluation_id"}
    assert any("REGIONE COMPLESSA" in w for w in result["assessment"]["warnings"])
    assert not case["analyses"] and not case["evaluations"]


def test_table_summaries_refresh_data_and_policy_without_pvs1_or_save_tickets(frequencies, monkeypatch):
    case, policy, data, reads = frequencies
    result = api.automatic_classification(case["payload"])
    identity = by_disease(result)["MONDO:1"]["identity"]
    variant = worksheets.variant_key(identity)
    case["analyses"].clear(); case["evaluations"].clear()
    monkeypatch.setattr(api.saved_pvs1, "remember", lambda *a: pytest.fail("Table must not issue save tickets"))

    def summaries():
        rows = automatic_saved.batch_summaries(case["run_dir"], [identity], case["database"], {variant: 1})
        return {row["identity"]["disease"]: row for row in rows[variant]}

    assert summaries()["MONDO:1"]["points"] == 9
    policy["criteria"]["PM2"]["threshold"] = .000001
    assert summaries()["MONDO:1"]["applied_criteria"] == [dict(code="PVS1", strength="VERY_STRONG")]
    policy["criteria"]["PM2"]["threshold"] = .00001
    data["data"]["release"] = "unreviewed"
    assert summaries()["MONDO:1"]["points"] == 8
    assert not case["analyses"] and not case["evaluations"]


def test_registered_evaluator_reaches_detail_and_table_and_respects_population_policy(frequencies, monkeypatch):
    case, policy, _, _ = frequencies
    policy["criteria"]["PM2"]["not_with_criteria"] = ["BS2"]
    acmg_evaluation.prepare_automatic_classification(case["payload"], api._entry(case["payload"]["run_id"]))
    case["analyses"].clear()
    case["evaluations"].clear()

    def reader(identities, *, results):
        def evaluate(identity):
            if identity["disease"] != "MONDO:1":
                raise ValueError("Synthetic evidence unavailable")
            return AutomaticOutcome([dict(code="BS2", strength="STRONG", source="Synthetic test")], {})
        return evaluate

    prepared, population = acmg_evaluation.AUTOMATIC_EVALUATORS
    synthetic = acmg_evaluation.AutomaticEvaluator(("BS2",), reader=reader)
    monkeypatch.setattr(acmg_evaluation, "AUTOMATIC_EVALUATORS", (prepared, population, synthetic))
    response = api.automatic_classification(case["payload"])
    assert response["automatic_criteria"] == ["PVS1", "BA1", "BS1", "PM2", "BS2"]
    detail = by_disease(response)["MONDO:1"]
    unavailable = by_disease(response)["MONDO:2"]
    assert unavailable["assessment"]["requires_review"]
    assert "BS2 non valutabile: Synthetic evidence unavailable" in unavailable["assessment"]["warnings"]
    assert "pvs1" in unavailable and "population" in unavailable
    identity = detail["identity"]
    assert [row["code"] for row in detail["assessment"]["criteria"]] == ["PVS1", "BS2"]
    assert next(row for row in detail["population"]["results"] if row["code"] == "PM2")["status"] == "NOT_MET"
    assert next(row for row in PopulationReader().evaluate(identity)["results"] if row["code"] == "PM2")["status"] == "MET"

    monkeypatch.setattr(acmg_evaluation, "AUTOMATIC_EVALUATORS", (prepared, synthetic, population))
    variant = worksheets.variant_key(identity)
    summaries = automatic_saved.batch_summaries(case["run_dir"], [identity], case["database"], {variant: 1})
    summary = next(row for row in summaries[variant] if row["identity"] == identity)
    assert summary["points"] == detail["assessment"]["total_points"] == 4
    assert [row["code"] for row in summary["applied_criteria"]] == ["PVS1", "BS2"]
    assert not case["analyses"] and not case["evaluations"]


def test_ba1_supersedes_bs1_and_conflicts_with_active_pvs1(frequencies):
    case, policy, data, reads = frequencies
    data["data"]["datasets"] = packet(.1, .09)["data"]["datasets"]
    active = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]["assessment"]
    assert active["classification"] == "VUS" and active["requires_review"]
    assert {row["code"] for row in active["criteria"]} == {"PVS1", "BA1"}
    policy["disease"] = "MONDO:2"
    inactive = by_disease(api.automatic_classification(case["payload"]))["MONDO:2"]["assessment"]
    assert inactive["classification"] == "BENIGN" and not inactive["requires_review"]
    assert [row["code"] for row in inactive["criteria"]] == ["BA1"]


def test_automatic_population_criteria_are_verified_and_archived_on_explicit_save(frequencies, monkeypatch, tmp_path):
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))
    case, policy, data, reads = frequencies
    result = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    identity = result["identity"]
    selection = {**case["payload"], "context_id": result["context_id"], "interpretation_context": dict(
        gene={"identifier": identity["gene"]}, disease={"identifier": identity["disease"]},
        inheritance_modes=identity["inheritance"])}
    request = {**selection, "signature": api.load_classification(selection)["signature"],
               "criteria": result["assessment"]["criteria"]}
    saved = api.save_classification(request)["saved"]
    assert saved["assessment"]["total_points"] == 9
    assert saved["assessment"]["population_evidence"]["profile"]["id"] == policy["id"]
    assert "automatic_pvs1" in saved["assessment"]
    assert not api.load_classification(selection)["needs_review"]
    assert not by_disease(api.automatic_classification(case["payload"])).get("MONDO:1")
    data["data"]["datasets"] = packet(.002, .0005)["data"]["datasets"]
    assert api.load_classification(selection)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**request, "expected_revision": 1})


def test_invalid_registry_marks_review_without_losing_molecular_result(frequencies, monkeypatch):
    case, _, _, _ = frequencies
    api.automatic_classification(case["payload"])
    case["analyses"].clear(); case["evaluations"].clear()

    def invalid(_):
        raise ValueError("Invalid reviewed policy")

    monkeypatch.setattr(api.acmg_population_rules, "select", invalid)
    result = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]
    assert result["assessment"]["total_points"] == 8 and result["assessment"]["requires_review"]
    assert result["population"]["error"] == "Invalid reviewed policy"
    assert not case["analyses"] and not case["evaluations"]


def test_browser_revision_tracks_population_and_registry_separately_from_pvs1(frequencies, monkeypatch, tmp_path):
    case, policy, data, _ = frequencies
    identity = by_disease(api.automatic_classification(case["payload"]))["MONDO:1"]["identity"]
    source = automatic_saved.source_revision("GRCh38")
    registry = tmp_path / "policies.json"
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(registry))

    def revision():
        return PopulationReader().view_revision(identity)

    missing_registry = revision()
    registry.write_text('{"schema_version":1,"profiles":[]}')
    initial = revision()
    assert missing_registry != initial
    data["data"]["retrieved_at"] = "later cache access"
    assert revision() == initial
    data["data"]["datasets"] = packet(.002, .0005)["data"]["datasets"]
    changed_data = revision()
    assert changed_data != initial
    registry.write_text('{"schema_version":1, "profiles": []}')
    assert revision() != changed_data
    assert automatic_saved.source_revision("GRCh38") == source


def test_population_still_evaluates_when_molecular_analysis_fails(frequencies, monkeypatch):
    case, policy, data, reads = frequencies
    policy["disease"] = "MONDO:2"
    data["data"]["datasets"] = packet(.1, .09)["data"]["datasets"]

    def failed(*args):
        raise ValueError("Molecular reference unavailable")

    monkeypatch.setattr(acmg_evaluation, "prepare_pvs1_input", failed)
    result = by_disease(api.automatic_classification(case["payload"]))["MONDO:2"]
    assert result["error"] == "Molecular reference unavailable"
    assert result["assessment"]["classification"] == "BENIGN" and result["assessment"]["requires_review"]
    assert result["assessment"]["criteria"][0]["code"] == "BA1"
