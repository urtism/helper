"""Seven independently pinned cardiomyopathy VCEPs, eight exact AD contexts.

Source thresholds are real; every allele/count packet here is synthetic.
"""
import copy

import pytest

from helper_next.core import acmg_evaluation
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_classification import combine
from helper_next.core.acmg_population_automatic import PopulationReader
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet, joint


HCM = "MONDO:0005045"
DCM = "MONDO:0005021"
CASES = [
    ("GN095", "HGNC:7551", HCM, .0002),  # MYBPC3.
    ("GN098", "HGNC:11947", HCM, .0001),  # TNNI3.
    ("GN099", "HGNC:11949", HCM, .0001),  # TNNT2.
    ("GN099", "HGNC:11949", DCM, .0001),
    ("GN100", "HGNC:12010", HCM, .0001),  # TPM1.
    ("GN101", "HGNC:143", HCM, .0001),  # ACTC1.
    ("GN102", "HGNC:7583", HCM, .0001),  # MYL2.
    ("GN103", "HGNC:7584", HCM, .0001),  # MYL3.
]


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))


def chosen(case):
    return {**identity(), "gene": case[1], "disease": case[2]}


def evaluate(case, data):
    selected = chosen(case)
    return population.evaluate(selected, data, rules.select(selected), policy_coverage=rules.coverage(selected))


@pytest.mark.parametrize("case", CASES)
def test_exact_pinned_source_context_metric_release_and_badge(case):
    selected = chosen(case)
    source = rules.select(selected)
    assert source["policy_type"] == "VCEP" and source["version"] == "1.0"
    assert source["parameters"]["cspec_id"] == case[0]
    assert source["source"].endswith(case[0] + "?version=1.0")
    assert source["parameters"]["source_verified_on"] == "2026-11-18"
    assert source["gnomad_releases"] == ["4.1.1"]
    assert source["criteria"]["PM2"]["metric"] == "AF_UPPER95"
    assert source["criteria"]["PM2"]["threshold"] == .00004
    assert source["criteria"]["BS1"]["threshold"] == case[3]
    assert source["criteria"]["PM2"]["confidence_method"] == "CLOPPER_PEARSON_ONE_SIDED"
    assert rules.policy_summary(selected, source)["panel_name"] == "Cardiomyopathy Expert Panel"
    for change in (dict(disease="MONDO:9999999"), dict(inheritance=["AUTOSOMAL_RECESSIVE"])):
        fallback = rules.select({**selected, **change})
        assert fallback["policy_type"] == "LOCAL_STANDARD"
        assert "BA1" not in fallback["criteria"]
    old = packet()
    old["data"]["release"] = "2.1.1"
    assert not evaluate(case, old)["criteria"]  # No old singleton shortcut on v4.


@pytest.mark.parametrize("case", CASES)
def test_benign_boundaries_and_grey_zone_are_gene_specific(case):
    for faf, expected in [(.001, "BA1"), (.001 - 1e-10, "BS1"),
                          (case[3], "BS1"), (case[3] - 1e-10, None)]:
        result = evaluate(case, packet(500, 200000, faf=faf))
        assert [row["code"] for row in result["criteria"]] == ([expected] if expected else [])
        if expected == "BA1":
            assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    result = evaluate(case, packet(100, 9999, faf=.001))
    assert not result["criteria"]


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("ac,an", [(1, 120000), (2, 160000), (3, 195000), (4, 230000)])
def test_each_source_count_route_is_cross_checked_with_exact_upper_ci(case, ac, an):
    result = evaluate(case, packet(ac, an))
    assert [row["code"] for row in result["criteria"]] == ["PM2"]
    row = outcomes(result)["PM2"]
    assert row["value"] <= .00004 and row["strength"] == "SUPPORTING"
    assert row["calculation"]["count_route"]["matched"] == dict(maximum_ac=ac, minimum_an=an)
    assert row["calculation"]["activation_route"] == "COUNT_TABLE_AND_UPPER_CI"


@pytest.mark.parametrize("case", CASES)
def test_upper_ci_route_outside_count_table_and_zero_faf_are_distinct(case):
    row = outcomes(evaluate(case, packet(1, 119999)))["PM2"]
    assert row["status"] == "MET" and row["calculation"]["count_route"]["status"] == "NOT_MET"
    assert row["calculation"]["activation_route"] == "UPPER_CI"
    row = outcomes(evaluate(case, packet(1, 50000, faf=0)))["PM2"]
    assert row["calculation"]["observed_af"] < .00004 < row["value"]
    assert row["status"] == "NOT_MET"  # Low raw AF and zero lower FAF are insufficient.


@pytest.mark.parametrize("case", CASES)
def test_missing_founder_counts_quality_and_unverified_absence_remain_guarded(case):
    data = packet(1, 120000, others={"fin": (1, 200000)})
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"
    data = packet()
    joint(data)["populations"].pop(0)
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"
    data = packet()
    joint(data).update(flags=["discrepant_frequencies"])
    assert not evaluate(case, data)["criteria"]
    data = packet(0, 200000)
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"
    joint(data).update(absence_evaluable=True, absence_source="Synthetic all-sites evidence", coverage=dict(adequate=True))
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "MET"


def test_mybpc3_differs_from_myh7_and_other_sarcomere_genes():
    data = packet(500, 200000, faf=.00015)
    assert not evaluate(CASES[0], data)["criteria"]
    assert evaluate(CASES[1], data)["criteria"][0]["code"] == "BS1"
    # Only TNNT2 has a DCM context among these seven source documents.
    for case in CASES:
        if case[0] != "GN099":
            assert rules.select({**chosen(case), "disease": DCM})["policy_type"] == "LOCAL_STANDARD"


def test_myl2_myl3_recessive_caution_and_epidemiological_assumptions_are_preserved():
    for case in CASES:
        source = rules.select(chosen(case))
        assumptions = source["parameters"]["applicability"]
        assert assumptions["source"] == source["source"]
        assert assumptions["BA1_BS1"]["disease_prevalence_maximum"] == 1 / 300
        assert assumptions["PM2"]["minimum_penetrance"] == .5
        if case[0] in {"GN102", "GN103"}:
            assert "recessive HCM" in assumptions["inheritance_caveat"]


def test_missing_faf_reconstruction_is_reused_without_replacing_pm2_upper_ci():
    data = packet(500, 200000, faf=None)
    joint(data)["grpmax_faf95_population"] = None
    for case in CASES:
        result = evaluate(case, data)
        assert [row["code"] for row in result["criteria"]] == ["BA1"]
        assert outcomes(result)["BA1"]["faf_source"] == "RECONSTRUCTED"
        assert outcomes(result)["PM2"]["metric"] == "AF_UPPER95"


def test_published_cardiomyopathy_profiles_cannot_be_overridden():
    selected = chosen(CASES[0])
    original = rules.select(selected)
    assert not rules.threshold_settings(selected, original)["enabled"]
    with pytest.raises(ValueError, match="VCEP"):
        rules.save_thresholds(selected, dict(BS1=.0003, PM2=.00003), expected_revision=0, profile_digest="")
    assert rules.select(selected) == original


def test_automatic_views_reuse_one_cached_allele_across_all_eight_contexts(monkeypatch):
    calls = []
    data = packet()
    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False
        calls.append(copy.deepcopy(identity))
        return data
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No PVS1 rerun"))
    reader = PopulationReader()
    for case in CASES:
        result = reader.apply(dict(identity=chosen(case), assessment=combine([])))
        assert result["assessment"]["criteria"][0]["code"] == "PM2"
        assert result["population"]["profile_id"].startswith("cspec-" + case[0])
    assert len(calls) == 1
