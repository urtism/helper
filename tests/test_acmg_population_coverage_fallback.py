"""Coverage warns for benign criteria and guards provisional PM2 activation."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_report as report
from helper_next.core.acmg_population_automatic import PopulationReader
from test_acmg_population import identity, outcomes, profile
from test_acmg_population_discrepancy import discrepant
from test_acmg_population_myh7 import packet as complete_packet


@pytest.fixture(autouse=True)
def isolated(monkeypatch, tmp_path):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "preferences.sqlite"))


def coverage_case(adequate="genomes", *, rare=False):
    data = discrepant(.000004, .000008, exome_faf=0, genome_faf=0) if rare else discrepant()
    datasets = data["data"]["datasets"]
    datasets["joint"].update(filters=[], coverage=dict(available=True, adequate=False, method="ALL_COMPONENTS"))
    for name in ("exomes", "genomes"):
        datasets[name]["coverage"] = dict(available=True, adequate=name == adequate, mean=35 if name == adequate else 9,
                                         over_20=.95 if name == adequate else .7, scope="site")
    return data


@pytest.mark.parametrize("adequate", ["exomes", "genomes"])
def test_benign_criteria_use_highest_valid_cohort_with_coverage_warning(adequate):
    data = coverage_case(adequate)
    before = copy.deepcopy(data)
    result = population.evaluate(identity(), data, profile())
    excluded = "genomes" if adequate == "exomes" else "exomes"
    code = "BA1"
    row = outcomes(result)[code]
    warning = "COPERTURA gnomAD: Copertura " + excluded.upper()
    assert row["status"] == "MET" and row["value"] == .09 and row["dataset"] == "exomes"
    assert row["frequency_selection"]["coverage_excluded"] == []
    assert row["frequency_selection"]["trigger"] == "COVERAGE_WARNING_ONLY"
    assert result["dataset"] == "exomes" and not result["requires_review"]
    assert any(warning in w for w in result["warnings"])
    assert all(warning in r["reason"] for r in result["results"])
    assert warning in result["criteria"][0]["note"]
    assert data == before and result["evidence"][excluded]["coverage"]["adequate"] is False


@pytest.mark.parametrize("adequate", ["exomes", "genomes"])
def test_quantitative_pm2_can_use_a_single_explicitly_adequate_cohort(adequate):
    result = population.evaluate(identity(), coverage_case(adequate, rare=True), profile())
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET" and row["dataset"] == adequate
    assert row["ac"] > 0 and row["an"] > 0 and result["warnings"]


def test_standard_pm2_uses_covered_total_and_does_not_require_complete_ancestries():
    data = complete_packet(2, 120000)
    joint = data["data"]["datasets"]["joint"]
    for name, ac, adequate in (("exomes", 1, False), ("genomes", 1, True)):
        row = copy.deepcopy(complete_packet(ac, 120000)["data"]["datasets"]["joint"])
        row["coverage"] = dict(available=True, adequate=adequate, mean=35 if adequate else 9,
                               over_20=.95 if adequate else .7)
        data["data"]["datasets"][name] = row
    joint["coverage"] = dict(available=True, adequate=False, method="ALL_COMPONENTS")
    result = population.evaluate(identity(), data, rules.select(identity()))
    row = outcomes(result)["PM2"]
    source=data["data"]["datasets"]["genomes"]
    assert row["status"] == "MET" and row["metric"] == "AF_GLOBAL" and row["dataset"] == "genomes"
    assert row["value"] == source["af"]
    assert (row["ac"], row["an"]) == (source["ac"], source["an"])
    data["data"]["datasets"]["genomes"]["populations"].pop()
    assert outcomes(population.evaluate(identity(), data, rules.select(identity())))["PM2"]["status"] == "MET"


def test_coverage_switch_cannot_hide_an_observed_contradiction_to_rarity():
    data = coverage_case(rare=True)
    high = discrepant(.1, .000008, exome_faf=.09, genome_faf=0)
    for name in ("joint", "exomes"):
        high["data"]["datasets"][name]["coverage"] = data["data"]["datasets"][name]["coverage"]
        data["data"]["datasets"][name] = high["data"]["datasets"][name]
    data["data"]["datasets"]["joint"]["filters"] = []
    row = outcomes(population.evaluate(identity(), data, profile()))["PM2"]
    assert row["status"] == "NOT_MET" and row["dataset"] == "exomes"
    assert row["calculation"]["frequency_before_quality"]["quality_checks_required_for_activation"] is False


@pytest.mark.parametrize("change", [
    {"filters": ["unknown_filter"]}, {"flags": ["unknown_quality_flag"]}, {"ac": None}, {"af": .99}, {"unreliable": True},
])
def test_other_joint_quality_or_count_failures_are_not_bypassed(change):
    data = coverage_case()
    data["data"]["datasets"]["joint"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"] and all(r["status"] == "NOT_EVALUABLE" for r in result["results"])


@pytest.mark.parametrize("change", [
    {"filters": ["unknown_filter"]}, {"flags": ["unknown_quality_flag"]}, {"an": None},
])
def test_valid_low_coverage_cohort_is_used_when_the_other_has_failed_quality(change):
    data = coverage_case()
    data["data"]["datasets"]["genomes"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["BA1"]["status"] == "MET" and outcomes(result)["BA1"]["dataset"] == "exomes"
    rejected = next(r for r in outcomes(result)["BA1"]["frequency_selection"]["candidates"] if r["dataset"] == "genomes")
    assert rejected["status"] == "NOT_EVALUABLE"


def test_discrepancy_and_coverage_warnings_are_both_preserved():
    data = coverage_case()
    data["data"]["datasets"]["joint"]["filters"] = ["discrepant_frequencies"]
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["BA1"]["status"] == "MET"
    assert "discrepant_frequencies" in result["criteria"][0]["note"]
    assert "COPERTURA gnomAD: Copertura EXOMES" in result["criteria"][0]["note"]


def test_specific_dataset_and_combined_count_requirements_remain_binding():
    data = coverage_case()
    source = profile()
    source["criteria"]["BA1"]["dataset_by_release"] = {"synthetic": "exomes"}
    source["criteria"]["BS1"]["minimum_joint_ac"] = data["data"]["datasets"]["joint"]["ac"] + 1
    result = population.evaluate(identity(), data, source)
    assert outcomes(result)["BA1"]["status"] == "MET" and outcomes(result)["BA1"]["dataset"] == "exomes"
    assert outcomes(result)["BS1"]["status"] == "NOT_EVALUABLE"


def test_adequate_joint_retains_original_comparison_and_no_fallback_warning():
    data = coverage_case()
    for row in data["data"]["datasets"].values():
        row["coverage"] = dict(available=True, adequate=True)
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["BA1"]["dataset"] == "joint" and not result["warnings"]


def public_case():
    return json.loads((Path(__file__).parent / "fixtures/acmg_population/exo1_coverage_20261123.json").read_text())


def test_public_exo1_replay_and_report_preserve_cohort_counts_and_warning():
    case = public_case()
    selected = case["identity"]
    result = population.evaluate(selected, case["packet"], rules.select(selected))
    row = outcomes(result)["BA1"]
    assert row["status"] == "MET" and row["dataset"] == "exomes" and row["population"] == "nfe"
    assert row["value"] == pytest.approx(.97530992) and (row["ac"], row["an"]) == (1059731, 1084822)
    assert outcomes(result)["BS1"]["status"] == "SUPERSEDED" and outcomes(result)["PM2"]["status"] == "NOT_MET"
    variant = dict(reference_build="GRCh38",chromosome="1",position=241881973,reference="C",alternate="T",samples=[])
    context = {**selected,"gene_label":"EXO1","disease_label":"Public context","transcripts":set(),
               "status":"SCENARIO_DISPONIBILE","note":""}
    exported = list(report.criterion_rows(variant,context,result,case["packet"]))
    assert all("COPERTURA gnomAD: Copertura EXOMES" in r["motivo"] for r in exported)
    ba1 = next(r for r in exported if r["criterio"] == "BA1")
    assert ba1["dataset"] == "exomes" and ba1["ac_dataset"] == result["evidence"]["exomes"]["ac"]
    assert json.loads(ba1["calcolo"])["frequency_selection"]["coverage_excluded"] == []
    assert report.check_rows(exported)["status"] == "PASS"


def test_automatic_view_includes_coverage_warning_without_changing_molecular_evidence(monkeypatch):
    from helper_next.core import acmg_classification as classification
    case = public_case()
    monkeypatch.setattr(PopulationReader, "_packet", lambda self, selected: case["packet"])
    molecular = dict(identity=case["identity"], assessment=classification.combine([]))
    before = copy.deepcopy(molecular)
    result = PopulationReader().apply(molecular)
    assert result["population"]["dataset"] == "exomes"
    assert any("COPERTURA gnomAD: Copertura EXOMES" in w for w in result["assessment"]["warnings"])
    assert result["assessment"]["criteria"][0]["code"] == "BA1"
    assert molecular == before


def test_public_insertion_keeps_quality_and_coverage_warnings_for_both_cohorts():
    case = json.loads((Path(__file__).parent / "fixtures/acmg_population/exo1_insertion_quality_20261123.json").read_text())
    result = population.evaluate(case["identity"], case["packet"], rules.select(case["identity"]))
    assert [r["code"] for r in result["criteria"]] == ["BA1"]
    for row in result["results"]:
        fraction_note = "riferimento 80%" if row["code"] == "PM2" else "richiesto almeno 80%"
        for text in ("66,02%", fraction_note, "22,96×", "Avviso non bloccante"):
            assert text in row["reason"]
        assert row["frequency_selection"]["selected_dataset"] == "genomes"
        exomes = next(r for r in row["frequency_selection"]["candidates"] if r["dataset"] == "exomes")
        assert exomes["status"] in {"MET", "NOT_MET"}
        assert "AS_VQSR" in row["reason"]
    selected = case["identity"]
    variant = dict(reference_build="GRCh38", **{k: selected[k] for k in
                   ("chromosome", "position", "reference", "alternate")}, samples=[])
    context = {**selected, "gene_label":"EXO1", "disease_label":"Public context", "transcripts":set(),
               "status":"SCENARIO_DISPONIBILE", "note":""}
    rows = list(report.criterion_rows(variant, context, result, case["packet"]))
    assert all("66,02%" in r["motivo"] and "AS_VQSR" in r["motivo"] for r in rows)
    assert report.check_rows(rows)["status"] == "PASS"


def test_coverage_reason_uses_recorded_limits_without_inventing_missing_measurements():
    data = coverage_case()
    coverage = data["data"]["datasets"]["genomes"]["coverage"]
    coverage.update(adequate=False, mean=18, over_20=.65, minimum_mean=25, minimum_over_20=.9)
    reason = population._dataset_problem(data["data"]["datasets"]["genomes"], "Genome")
    assert "65%" in reason and "almeno 90%" in reason and "media 18×" in reason and "minimo 25×" in reason
    coverage.update(mean=None, over_20=None)
    reason = population._dataset_problem(data["data"]["datasets"]["genomes"], "Genome")
    assert "%" not in reason and "media" not in reason
