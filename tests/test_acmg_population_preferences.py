"""Local defaults and durable exact-context threshold edits, no patient data."""
import copy
from concurrent.futures import ThreadPoolExecutor
import json
import sqlite3

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population_preferences as preferences
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population as population
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_classification import combine
from test_acmg_classification import selected
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet
from test_pvs1_store import indexed


@pytest.fixture(autouse=True)
def isolate(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))


def settings(chosen=None):
    chosen = chosen or identity()
    return rules.threshold_settings(chosen, rules.select(chosen))


def save(chosen=None, bs1=.001, pm2=.00001):
    chosen = chosen or identity()
    state = settings(chosen)
    return rules.save_thresholds(chosen, dict(BS1=bs1, PM2=pm2), expected_revision=state["revision"], profile_digest=state["profile_digest"])


def test_read_only_defaults_create_no_database_and_keep_vcep_precedence():
    assert not preferences.path().exists()
    source = rules.select(identity())
    assert source["policy_type"] == "LOCAL_STANDARD"
    assert source["criteria"]["BS1"]["threshold"] == .01
    assert source["criteria"]["PM2"]["threshold"] == .0001
    assert source["criteria"]["PM2"]["metric"] == "AF_GLOBAL"
    assert source["parameters"]["clinical_validation"] is False
    myh7 = {**identity(), "gene": "HGNC:7577", "disease": "MONDO:0005045"}
    source = rules.select(myh7)
    assert source["policy_type"] == "VCEP"
    assert source["criteria"]["PM2"]["threshold"] == .00004
    assert not preferences.path().exists()


def test_read_during_first_database_initialization_remains_read_only():
    with sqlite3.connect(preferences.path()):
        pass
    assert rules.select(identity())["policy_type"] == "LOCAL_STANDARD"
    with sqlite3.connect(preferences.path()) as db:
        assert not db.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
    save()
    assert settings()["has_override"]


def test_defaults_and_manual_thresholds_produce_real_population_outcomes():
    data = packet(500, 200000, faf=.002)
    original = population.evaluate(identity(), data, rules.select(identity()))
    assert not original["criteria"]
    save()
    changed = population.evaluate(identity(), data, rules.select(identity()))
    assert [row["code"] for row in changed["criteria"]] == ["BS1"]
    assert changed["evidence_id"] != original["evidence_id"]
    data = packet(1, 120000)
    assert [row["code"] for row in population.evaluate(identity(), data, rules.standard(identity()))["criteria"]] == ["PM2"]


def test_edits_are_durable_cross_run_allele_transcript_and_assembly_but_context_specific():
    save()
    preferences._latest.cache_clear()
    same = {**identity(), "sample": "another-sample", "position": 9999, "transcript": "OTHER.1", "assembly": "GRCh37"}
    assert rules.select(same)["criteria"]["BS1"]["threshold"] == .001
    for changes in (dict(gene="HGNC:2"), dict(disease="MONDO:2"), dict(inheritance=["AUTOSOMAL_RECESSIVE"])):
        assert rules.select({**same, **changes})["criteria"]["BS1"]["threshold"] == .01
    raw = preferences.path().read_bytes()
    assert b"another-sample" not in raw and b"OTHER.1" not in raw
    assert settings()["has_override"] and settings()["revision"] == 1


def test_updates_and_reset_are_versioned_keep_history_and_restore_baseline():
    original = rules.select(identity())
    initial_revision = rules.revision()
    save()
    assert rules.revision() != initial_revision
    save(bs1=.002)
    assert preferences.latest(identity())["revision"] == 2
    state = settings()
    rules.save_thresholds(identity(), None, expected_revision=state["revision"], profile_digest=state["profile_digest"], reset=True)
    assert rules.select(identity()) == original
    assert not settings()["has_override"] and settings()["revision"] == 3
    with sqlite3.connect(preferences.path()) as db:
        assert db.execute("SELECT count(*) FROM population_threshold_history").fetchone()[0] == 3
        assert db.execute("SELECT profile_json FROM population_threshold_history ORDER BY revision DESC LIMIT 1").fetchone()[0] is None
        plan = db.execute("EXPLAIN QUERY PLAN SELECT * FROM population_threshold_heads WHERE context_key=?", (preferences.context_key(identity()),)).fetchall()
        assert any("SEARCH" in row[3] for row in plan)


@pytest.mark.parametrize("values", [dict(BS1=True, PM2=.00001), dict(BS1=float("nan"), PM2=.00001),
    dict(BS1=.001, PM2=.001), dict(BS1=.06, PM2=.00001), dict(BS1=0, PM2=.00001), dict(BS1=.01)])
def test_invalid_or_overlapping_thresholds_do_not_write(values):
    state = settings()
    with pytest.raises(ValueError):
        rules.save_thresholds(identity(), values, expected_revision=0, profile_digest=state["profile_digest"])
    assert not preferences.path().exists()


def test_two_editors_cannot_overwrite_each_other():
    state = settings()
    def edit(value):
        try:
            rules.save_thresholds(identity(), dict(BS1=value, PM2=.00001), expected_revision=state["revision"], profile_digest=state["profile_digest"])
            return "SAVED"
        except preferences.PreferenceConflict:
            return "CONFLICT"
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(edit, [.001, .002]))
    assert sorted(results) == ["CONFLICT", "SAVED"]
    assert settings()["revision"] == 1


def test_context_tampering_or_an_external_registry_cannot_write_preferences(tmp_path, monkeypatch):
    profile = rules.standard(identity())
    with pytest.raises(ValueError, match="contesto"):
        preferences.save({**identity(), "disease": "MONDO:2"}, profile, 0)
    state = settings()
    registry = tmp_path / "registry.json"
    registry.write_text('{"schema_version":1,"profiles":[]}')
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(registry))
    assert rules.select(identity()) is None
    with pytest.raises(ValueError, match="registro"):
        rules.save_thresholds(identity(), dict(BS1=.001, PM2=.00001), expected_revision=0, profile_digest=state["profile_digest"])
    assert not preferences.path().exists()


def test_myh7_ignores_legacy_local_override_without_rewriting_history():
    chosen = {**identity(), "gene": "HGNC:7577", "disease": "MONDO:0005045"}
    original = rules.select(chosen)
    saved = rules.standard(chosen)
    saved.update(policy_type="LOCAL_OVERRIDE", parameters={"local_override": {"base_source": original["source"]}})
    preferences.save(chosen, saved, 0)
    before = preferences.path().read_bytes()
    assert rules.select(chosen) == original
    assert not settings(chosen)["enabled"]
    assert preferences.path().read_bytes() == before


def test_manual_profile_can_explicitly_enable_a_guarded_criterion():
    chosen = {**identity(), "gene": "HGNC:4886"}
    assert "BS1" in settings(chosen)["unavailable_codes"]
    save(chosen)
    source = rules.select(chosen)
    assert source["criteria"]["BS1"]["threshold"] == .001
    assert source["parameters"]["local_override"]["enabled_criteria"] == ["BS1"]
    assert "BA1" not in source["criteria"]


@pytest.fixture
def preferences_api(selected, monkeypatch):
    _, _, payload = selected
    data = packet(500, 200000, faf=.002)
    def cached(self, chosen, attached=None, fetch=False):
        assert fetch is False
        return copy.deepcopy(data)
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular analysis"))
    monkeypatch.setattr(acmg_molecular_impact, "analyze_transcripts", lambda *a, **k: pytest.fail("No reference analysis"))
    return payload


def api_request(payload, bs1=.001, pm2=.00001):
    state = api.evaluate_population(payload)["threshold_settings"]
    return {**payload, "thresholds": dict(BS1=bs1, PM2=pm2), "expected_revision": state["revision"], "profile_digest": state["profile_digest"], "include_evidence": False}


def test_api_save_recalculates_and_worksheet_save_reload_remains_audited(preferences_api):
    payload = preferences_api
    result = api.save_population_thresholds(api_request(payload))
    assert "evidence" not in result and result["threshold_settings"]["revision"] == 1
    assert result["criteria"][0]["code"] == "BS1"
    # Threshold saving does not silently save the patient's classification.
    assert api.load_classification(payload)["saved"] is None
    worksheet = {**payload, "criteria": result["criteria"], "signature": api.load_classification(payload)["signature"]}
    saved = api.save_classification(worksheet)["saved"]
    assert saved["assessment"]["population_evidence"]["profile"]["policy_type"] == "LOCAL_OVERRIDE"
    assert not api.load_classification(payload)["needs_review"]
    api.save_population_thresholds(api_request(payload, bs1=.003))
    assert api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**worksheet, "expected_revision": 1})
    reset = api.reset_population_thresholds(api_request(payload))
    assert reset["profile"]["policy_type"] == "LOCAL_STANDARD"
    assert not reset["threshold_settings"]["has_override"]


def test_api_rejects_stale_editor_wrong_annotation_and_invalid_values(preferences_api):
    payload = preferences_api
    request = api_request(payload)
    api.save_population_thresholds(request)
    with pytest.raises(HTTPException) as stale:
        api.save_population_thresholds(request)
    assert stale.value.status_code == 409
    for changed in [{**api_request(payload), "thresholds": dict(BS1=.001, PM2=.002)},
                    {**api_request(payload), "annotation_id": 999},
                    {**api_request(payload), "sample_id": 999}]:
        with pytest.raises(HTTPException):
            api.save_population_thresholds(changed)
    assert settings()["revision"] == 1


def test_automatic_views_refresh_on_preference_changes_without_pvs1(preferences_api):
    reader = PopulationReader()
    original = reader.apply(dict(identity=identity(), assessment=combine([])))
    assert not original["assessment"]["criteria"]
    initial_revision = reader.view_revision(identity())
    save()
    changed = PopulationReader().apply(dict(identity=identity(), assessment=combine([])))
    assert changed["assessment"]["criteria"][0]["code"] == "BS1"
    assert PopulationReader().view_revision(identity()) != initial_revision
