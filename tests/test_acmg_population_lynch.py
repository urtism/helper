"""Published InSiGHT population specifications; synthetic allele facts only."""
import gzip
import importlib.util
import json
from pathlib import Path
import sqlite3

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_preferences as preferences
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_classification import combine
from test_acmg_classification import selected
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet, joint
from test_pvs1_store import indexed


CASES = [
    ("HGNC:7127", "MONDO:0012249", "GN115", .001, .0001),
    ("HGNC:7325", "MONDO:0007356", "GN137", .001, .0001),
    ("HGNC:7329", "MONDO:0005835", "GN138", .0022, .00022),
    ("HGNC:9122", "MONDO:0013699", "GN139", .0028, .00028),
]


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))


def chosen(case=CASES[0]):
    return {**identity(), "gene": case[0], "disease": case[1]}


def save_review(context, state="NOT_FOUNDER", **changes):
    profile = rules.select(context)
    settings = reviews.settings(context, profile)
    return reviews.save(context, profile, **dict(state=state, reference="Synthetic reference for software testing",
        note="Synthetic founder review; not a clinical assertion", expected_revision=settings["revision"],
        profile_digest=settings["profile_digest"], **changes))


def evaluate(context, data, review=None):
    return population.evaluate(context, data, rules.select(context), policy_coverage=rules.coverage(context), founder_review=review)


def test_published_sources_rebuild_offline_and_mutated_prose_or_release_is_rejected(tmp_path):
    spec = importlib.util.spec_from_file_location("lynch_import", Path(__file__).parents[1] / "scripts/import_acmg_population_lynch.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    fixture = Path(__file__).parent / "fixtures/acmg_population/lynch_cspec"
    for path in fixture.glob("*.html.gz"):
        (tmp_path / path.name.removesuffix(".gz")).write_bytes(gzip.decompress(path.read_bytes()))
    expected = json.loads((rules.RESOURCES / "acmg_population_lynch.json").read_text())
    assert module.build(tmp_path, "2026-11-17") == expected
    path = tmp_path / "GN139-2.0.html"
    raw = path.read_text()
    path.write_text(raw.replace("≥ 0.00028", "≥ 0.000028"))
    with pytest.raises(ValueError, match="Testo pubblicato modificato"):
        module.build(tmp_path, "2026-11-17")
    path.write_text(raw)
    path = tmp_path / "GN115-versions.html"
    path.write_text(path.read_text().replace("3/5/2026", "Unknown"))
    with pytest.raises(ValueError, match="Versione pubblicata"):
        module.build(tmp_path, "2026-11-17")


@pytest.mark.parametrize("case", CASES)
def test_four_exact_contexts_use_published_v2_not_reopened_json_or_local_defaults(case):
    context = chosen(case)
    profile = rules.select(context)
    assert profile["policy_type"] == "VCEP" and profile["version"] == "2.0"
    assert profile["parameters"]["cspec_id"] == case[2]
    assert profile["criteria"]["BA1"]["threshold"] == case[3]
    assert profile["criteria"]["BS1"]["threshold"] == case[4]
    assert profile["criteria"]["PM2"]["metric"] == "AF_GLOBAL"
    assert profile["criteria"]["PM2"]["population_selection"] == "HIGHEST_DATASET_TOTAL_AF"
    assert profile["criteria"]["PM2"]["threshold"] == .00002
    assert rules.coverage(context)["sources"][0]["released"] is True
    assert not preferences.path().exists()  # All reads remain read-only.
    for change in [dict(disease="MONDO:9999999"), dict(disease="MONDO:0010159", inheritance=["AUTOSOMAL_RECESSIVE"])]:
        assert rules.select({**context, **change})["policy_type"] == "LOCAL_STANDARD"
    assert rules.select({**context, "gene": "HGNC:11529"})["policy_type"] == "LOCAL_STANDARD"  # EPCAM.


@pytest.mark.parametrize("case", CASES)
def test_benign_bands_require_explicit_founder_review_and_preserve_exact_boundaries(case):
    context = chosen(case)
    for faf, expected in [(case[3], "BA1"), (case[3] - 1e-10, "BS1"), (case[4], "BS1"), (case[4] - 1e-10, None)]:
        data = packet(1000, 200000, faf=faf)
        pending = evaluate(context, data)
        assert not pending["criteria"]
        if expected:
            assert "fondatrice" in outcomes(pending)[expected]["reason"]
            assert outcomes(pending)[expected]["threshold"] is not None
        reviewed = dict(key=reviews.review_key(context, rules.select(context)), state="NOT_FOUNDER", reference="test", note="test")
        result = evaluate(context, data, reviewed)
        assert [row["code"] for row in result["criteria"]] == ([expected] if expected else [])
        assert result["founder_review"] == reviewed
        founder = evaluate(context, data, {**reviewed, "state": "FOUNDER"})
        assert not founder["criteria"]
        assert outcomes(founder)["BA1"]["status"] == outcomes(founder)["BS1"]["status"] == "EXCLUDED"


@pytest.mark.parametrize("ac,an,expected", [(1, 60000, "MET"), (34, 100000, "NOT_MET"), (35, 100000, "NOT_MET")])
def test_pm2_uses_strict_observed_af_not_faf_or_myh7_upper_bound(ac, an, expected):
    result = evaluate(chosen(), packet(ac, an, faf=0))
    assert outcomes(result)["PM2"]["status"] == expected
    assert outcomes(result)["PM2"]["metric"] == "AF_GLOBAL"
    assert not result["founder_review"]  # Rarity does not require a benign-code founder review.


def test_pm2_missing_counts_absence_quality_and_founder_populations_are_guarded():
    for change in [lambda d: joint(d).update(an=None),
                   lambda d: joint(d).update(af=.5),
                   lambda d: joint(d).update(flags=["discrepant_frequencies"]),
                   lambda d: joint(d).update(filters=["unknown_filter"])]:
        data = packet()
        change(data)
        assert outcomes(evaluate(chosen(), data))["PM2"]["status"] == "NOT_EVALUABLE"
    # A small valid denominator is not a source-specified quality failure.
    assert outcomes(evaluate(chosen(), packet(1, 1000)))["PM2"]["status"] == "MET"
    data = packet(0, 200000)
    assert outcomes(evaluate(chosen(), data))["PM2"]["status"] == "NOT_EVALUABLE"
    joint(data).update(absence_evaluable=True, absence_source="Synthetic all-sites", coverage=dict(adequate=True))
    assert outcomes(evaluate(chosen(), data))["PM2"]["status"] == "MET"
    data = packet(1, 120000, others={"asj": (1, 10000)})
    result = evaluate(chosen(), data)
    assert outcomes(result)["PM2"]["status"] == "MET"
    assert any("ASJ" in warning for warning in outcomes(result)["PM2"]["warnings"])


def test_missing_faf_reconstruction_preserves_founder_guard():
    context = chosen()
    data = packet(500, 200000, faf=None)
    joint(data)["grpmax_faf95_population"] = None
    assert not evaluate(context, data)["criteria"]
    reviewed = save_review(context)
    result = evaluate(context, data, reviewed)
    assert result["criteria"][0]["code"] == "BA1"
    assert outcomes(result)["BA1"]["faf_source"] == "RECONSTRUCTED"
    profile = rules.select(context)
    assert not rules.threshold_settings(context, profile)["enabled"]
    assert reviews.latest(context, profile) == reviewed
    assert not evaluate(context, data)["criteria"]


def test_review_scope_history_conflict_revocation_and_no_write_on_invalid_input():
    context = chosen()
    state = reviews.settings(context, rules.select(context))
    with pytest.raises(ValueError, match="fonte e motivazione"):
        reviews.save(context, rules.select(context), state="NOT_FOUNDER", reference="", note="", expected_revision=0, profile_digest=state["profile_digest"])
    assert not preferences.path().exists()
    first = save_review(context)
    for change in [dict(position=1101), dict(disease="MONDO:9999999"), dict(assembly="GRCh37"), dict(alternate="A")]:
        assert reviews.latest({**context, **change}, rules.select(context)) is None
    assert reviews.latest({**context, "sample":"other", "transcript":"TX.2", "run_id":"other"}, rules.select(context)) == first
    with pytest.raises(preferences.PreferenceConflict):
        reviews.save(context, rules.select(context), state="NOT_FOUNDER", reference="test", note="test", expected_revision=0, profile_digest=state["profile_digest"])
    revoked = save_review(context, "UNKNOWN")
    assert revoked["revision"] == 2 and not evaluate(context, packet(500, 200000, faf=.0003), revoked)["criteria"]
    with sqlite3.connect(preferences.path()) as db:
        assert db.execute("SELECT COUNT(*) FROM population_founder_reviews").fetchone()[0] == 2


@pytest.fixture
def lynch_api(selected, monkeypatch):
    _, _, payload = selected
    original = api._classification_selection
    def selection(body):
        run, context, signature, splice = original(body)
        return run, {**context, "gene": CASES[0][0], "disease": CASES[0][1]}, signature, splice
    monkeypatch.setattr(api, "_classification_selection", selection)
    def cached(self, context, attached=None, fetch=False):
        assert fetch is False
        return packet(500, 200000, faf=.0003)
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular analysis"))
    monkeypatch.setattr(acmg_molecular_impact, "analyze_transcripts", lambda *a, **k: pytest.fail("No sequence analysis"))
    return payload


def test_api_review_save_audit_staleness_and_automatic_cache_refresh(lynch_api):
    payload = lynch_api
    result = api.evaluate_population({**payload, "founder_review":dict(state="NOT_FOUNDER")})
    assert not result["criteria"]  # Posted evidence cannot bypass a persisted review.
    settings = result["founder_settings"]
    reader = PopulationReader()
    revision = reader.view_revision(chosen())
    body = {**payload, "state":"NOT_FOUNDER", "review_reference":"Synthetic reference", "review_note":"Synthetic review",
            "expected_revision":settings["revision"], "profile_digest":settings["profile_digest"], "include_evidence":False}
    reviewed = api.save_population_founder_review(body)
    assert reviewed["criteria"][0]["code"] == "BS1" and "evidence" not in reviewed
    assert reader.view_revision(chosen()) != revision
    automatic = reader.apply(dict(identity=chosen(), assessment=combine([])))
    assert automatic["assessment"]["criteria"][0]["code"] == "BS1"
    loaded = api.load_classification(payload)
    assert loaded["population_policy"] == reviewed["population_policy"]
    assert "InSiGHT" in loaded["population_policy"]["panel_name"]
    assert loaded["population_policy"]["cspec_id"] == "GN115"
    assert loaded["saved"] is None
    saved = api.save_classification({**payload, "signature":loaded["signature"], "criteria":reviewed["criteria"]})["saved"]
    assert saved["assessment"]["population_evidence"]["founder_review"]["note"] == "Synthetic review"
    assert not api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException) as conflict:
        api.save_population_founder_review(body)
    assert conflict.value.status_code == 409
    revoked = api.save_population_founder_review({**body, "state":"UNKNOWN", "expected_revision":1})
    assert not revoked["criteria"] and api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**payload, "signature":loaded["signature"], "criteria":reviewed["criteria"], "expected_revision":1})


def test_api_tampered_selection_and_unsupported_profile_are_rejected(lynch_api):
    result = api.evaluate_population(lynch_api)
    body = {**lynch_api, "state":"NOT_FOUNDER", "review_reference":"test", "review_note":"test", "expected_revision":0,
            "profile_digest":result["founder_settings"]["profile_digest"]}
    for change in [dict(annotation_id=9999), dict(sample_id=9999), dict(profile_digest="changed"), dict(state="APPROVED"), dict(review_note="")]:
        with pytest.raises(HTTPException):
            api.save_population_founder_review({**body, **change})
    assert not preferences.path().exists()


def test_repeated_automatic_reads_reuse_allele_and_review_cache(monkeypatch):
    context = chosen()
    save_review(context)
    reads = []
    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False
        reads.append(identity)
        return packet(500, 200000, faf=.0003)
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    reviews._latest.cache_clear()
    reader = PopulationReader()
    for n in range(25):
        assert reader.evaluate({**context, "sample":str(n)})["criteria"][0]["code"] == "BS1"
    assert len(reads) == 1
    assert reviews._latest.cache_info().misses == 1
    assert reviews._latest.cache_info().hits == 24
