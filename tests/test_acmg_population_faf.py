"""Missing FAF95: auditable Poisson reconstruction, clinical threshold safeguards."""
import copy
import json

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population_statistics as statistics
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_classification import combine
from test_acmg_classification import selected
from test_acmg_population import outcomes, profile
from test_acmg_population_myh7 import identity, packet, joint, REFERENCE
from test_pvs1_store import indexed


@pytest.fixture(autouse=True)
def bundled(monkeypatch, tmp_path):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))


def missing(ac=500, an=200000, **kwargs):
    data = packet(ac, an, **kwargs)
    joint(data).update(grpmax_faf95=None, grpmax_faf95_population=None)
    return data


def evaluate(data, source=None, chosen=None):
    chosen = chosen or identity()
    return population.evaluate(chosen, data, source or rules.select(chosen))


@pytest.mark.parametrize("ac,code", [(500, "BA1"), (50, "BS1"), (10, None)])
def test_missing_faf_reconstructs_benign_criteria_without_modifying_source_packet(ac, code):
    data = missing(ac)
    original = copy.deepcopy(data)
    result = evaluate(data)
    assert [row["code"] for row in result["criteria"]] == ([code] if code else [])
    row = outcomes(result)[code or "BS1"]
    assert row["faf_source"] == "RECONSTRUCTED"
    assert row["faf_calculation"]["method"] == "POISSON_FILTERING_AF"
    assert row["population"] == "nfe"
    assert row["value"] < ac / 200000
    assert data == original
    assert result["evidence"]["joint"]["grpmax_faf95"] is None


def test_general_ba1_can_use_missing_faf_reconstruction_too():
    chosen = {**identity(), "gene": "HGNC:1", "disease": "MONDO:1"}
    result = evaluate(missing(20000), chosen=chosen)
    assert result["profile"]["policy_type"] == "LOCAL_STANDARD"
    assert result["criteria"][0]["code"] == "BA1"
    assert outcomes(result)["BA1"]["faf_source"] == "RECONSTRUCTED"


def test_official_faf_has_precedence_and_invalid_or_partial_metadata_is_not_replaced(monkeypatch):
    def unexpected(*a):
        pytest.fail("Existing FAF must not be recalculated")
    monkeypatch.setattr(statistics, "poisson_faf_interval", unexpected)
    data = packet(500, 200000, faf=.0015)
    result = evaluate(data)
    assert outcomes(result)["BA1"]["faf_source"] == "GNOMAD"
    assert result["criteria"][0]["code"] == "BA1"
    for changes in [dict(grpmax_faf95="invalid"), dict(grpmax_faf95_population=None)]:
        changed = copy.deepcopy(data)
        joint(changed).update(changes)
        assert outcomes(evaluate(changed))["BA1"]["status"] == "NOT_EVALUABLE"


def test_missing_faf_with_a_valid_population_hint_can_still_be_reconstructed():
    data = missing()
    joint(data)["grpmax_faf95_population"] = "nfe"
    row = outcomes(evaluate(data))["BA1"]
    assert row["status"] == "MET" and row["faf_source"] == "RECONSTRUCTED"


@pytest.mark.parametrize("problem", ["missing_group", "unknown_group", "bad_counts", "hidden_ac", "duplicate", "alias_duplicate", "bad_joint", "bad_exome", "small_an", "release"])
def test_untrusted_or_incomplete_inputs_cannot_be_rescued_by_reconstruction(problem):
    data = missing()
    groups = joint(data)["populations"]
    if problem == "missing_group":
        groups.pop(0)
    elif problem == "unknown_group":
        groups.append(dict(id="new_ancestry", ac=0, an=20, af=0))
    elif problem == "bad_counts":
        groups[0]["af"] = .5
    elif problem == "hidden_ac":
        joint(data).update(ac=501, af=501 / joint(data)["an"])
    elif problem == "duplicate":
        groups.append(copy.deepcopy(groups[0]))
    elif problem == "alias_duplicate":
        groups.append(dict(id="oth", ac=0, an=200000, af=0))
    elif problem == "bad_joint":
        joint(data)["filters"] = ["unknown_filter"]
    elif problem == "bad_exome":
        data["data"]["datasets"]["exomes"] = {**copy.deepcopy(joint(data)), "filters": ["unknown_filter"]}
    elif problem == "small_an":
        data = missing(500, 9999)
    else:
        data["data"]["release"] = "future"
    assert outcomes(evaluate(data))["BA1"]["status"] == "NOT_EVALUABLE"


def test_high_faf_is_selected_instead_of_highest_raw_af_and_founders_are_excluded():
    data = missing(500, 1000000, others={"eas": (1, 1000), "asj": (5000, 10000)})
    result = evaluate(data)
    row = outcomes(result)["BS1"]
    assert row["status"] == "MET" and row["population"] == "nfe"
    assert row["faf_calculation"]["excluded_populations"]
    assert row["value"] > .0001


def test_threshold_inside_precision_interval_does_not_activate_benign_or_rarity():
    data = missing(50)
    source = copy.deepcopy(rules.select(identity()))
    low, high = statistics.poisson_faf_interval(50, 200000)
    source["criteria"]["BS1"]["threshold"] = (low + high) / 2
    row = outcomes(evaluate(data, source))["BS1"]
    assert row["status"] == "NOT_EVALUABLE" and "precisione" in row["reason"]
    assert (row["ac"], row["an"]) == (50, 200000)
    source["criteria"].pop("BS1")
    source["criteria"]["PM2"] = dict(metric="FAF95", threshold=(low + high) / 2,
        operator="<=", minimum_an=2000, strength="SUPPORTING")
    assert outcomes(evaluate(data, source))["PM2"]["status"] == "NOT_EVALUABLE"


def test_upper_frequency_band_is_checked_against_the_entire_interval():
    data = missing(50)
    source = copy.deepcopy(rules.select(identity()))
    low, high = statistics.poisson_faf_interval(50, 200000)
    source["criteria"]["BS1"].update(maximum_threshold=(low + high) / 2, maximum_operator="<=")
    row = outcomes(evaluate(data, source))["BS1"]
    assert row["status"] == "NOT_EVALUABLE"


def test_faf_based_pm2_uses_conservative_upper_endpoint_without_generic_an_guard():
    chosen = {**identity(), "gene": "HGNC:12687", "disease": "MONDO:0008667"}  # VHL, FAF PM2.
    result = evaluate(missing(2, 1000000), chosen=chosen)
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET"
    assert row["value"] == row["faf_calculation"]["upper"]
    data = missing(2, 1000000, others={"eas": (0, 1000)})
    assert outcomes(evaluate(data, chosen=chosen))["PM2"]["status"] == "MET"
    # An explicit configured/source requirement still applies.
    source = copy.deepcopy(rules.select(chosen))
    source["criteria"]["PM2"]["minimum_an"] = 2000
    assert outcomes(evaluate(data, source, chosen))["PM2"]["status"] == "NOT_EVALUABLE"


def test_missing_faf_does_not_change_myh7_upper_ci_or_invent_absence():
    data = missing(1, 120000)
    row = outcomes(evaluate(data))["PM2"]
    assert row["status"] == "MET" and row["metric"] == "AF_UPPER95"
    assert "faf_calculation" not in row
    row = outcomes(evaluate(missing(0)))["PM2"]
    assert row["status"] == "NOT_EVALUABLE" and "Assenza" in row["reason"]


def test_failed_faf_calculation_does_not_hide_independent_myh7_pm2(monkeypatch):
    def unavailable(*a):
        raise ValueError("Synthetic numerical failure")
    monkeypatch.setattr(statistics, "poisson_faf_interval", unavailable)
    result = outcomes(evaluate(missing(1, 120000)))
    assert result["BA1"]["status"] == "NOT_EVALUABLE"
    assert "Synthetic numerical failure" in result["BA1"]["reason"]
    assert result["PM2"]["status"] == "MET"


def test_official_public_faf_values_are_inside_reconstructed_envelopes():
    for case in json.loads(REFERENCE.read_text())["cases"]:
        original = evaluate(case["packet"], chosen=case["identity"])
        official = case["packet"]["data"]["datasets"]["joint"]["grpmax_faf95"]
        if official is None or joint(case["packet"])["filters"]:
            continue
        data = copy.deepcopy(case["packet"])
        joint(data).update(grpmax_faf95=None, grpmax_faf95_population=None)
        rebuilt = evaluate(data, chosen=case["identity"])
        calculation = outcomes(rebuilt)["BA1"]["faf_calculation"]
        assert calculation["lower"] <= official <= calculation["upper"], case["name"]
        assert [r["code"] for r in rebuilt["criteria"]] == [r["code"] for r in original["criteria"]]


def test_automatic_view_uses_reconstructed_faf_without_fetching_or_writing(monkeypatch):
    data = missing()
    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False
        return data
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    result = PopulationReader().apply(dict(identity=identity(), assessment=combine([])))
    assert result["assessment"]["criteria"][0]["code"] == "BA1"
    assert result["population"]["results"][0]["faf_source"] == "RECONSTRUCTED"


def test_reconstructed_faf_save_reload_and_change_to_official_is_audited(selected, monkeypatch):
    _, _, payload = selected
    data, source = missing(), profile()
    source["gnomad_releases"] = ["4.1.1"]
    source["criteria"]["BS1"]["threshold"] = .0001
    monkeypatch.setattr(rules, "select", lambda identity: copy.deepcopy(source))
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", lambda *a, **k: copy.deepcopy(data))
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular analysis"))
    monkeypatch.setattr(acmg_molecular_impact, "analyze_transcripts", lambda *a, **k: pytest.fail("No reference analysis"))
    result = api.evaluate_population(payload)
    assert result["criteria"][0]["code"] == "BS1"
    compact = api.evaluate_population({**payload, "include_evidence": False})
    assert compact["evidence_id"] == result["evidence_id"]
    assert compact["results"][1]["faf_calculation"] == result["results"][1]["faf_calculation"]
    request = {**payload, "criteria": result["criteria"], "signature": api.load_classification(payload)["signature"]}
    saved = api.save_classification(request)["saved"]
    evidence = saved["assessment"]["population_evidence"]
    assert evidence["evidence"]["joint"]["grpmax_faf95"] is None
    assert evidence["results"][1]["faf_source"] == "RECONSTRUCTED"
    assert not api.load_classification(payload)["needs_review"]
    joint(data).update(grpmax_faf95=.002, grpmax_faf95_population="nfe")
    assert api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**request, "expected_revision": 1})
