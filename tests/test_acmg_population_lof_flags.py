"""LoF annotation flags do not replace population QC or change source facts."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_evidence_store as archive
from helper_next.core.acmg_sources import SourceManager
from test_acmg_population import identity, outcomes, packet, profile
from test_acmg_population_absence import cases, isolated


@pytest.mark.parametrize("annotation", [["lc_lof"], ["lof_flag"], ["lc_lof", "lof_flag"], ["LC_LOF"]])
@pytest.mark.parametrize("location", ["variant", "joint", "genomes"])
@pytest.mark.parametrize("af,faf,expected", [(.000002, 0, "PM2"), (.1, .09, "BA1")])
def test_functional_flags_keep_numerical_results_and_raw_evidence(annotation, location, af, faf, expected):
    data = packet(af, faf)
    if location == "variant":
        data["data"]["variant_flags"] = list(annotation)
    else:
        if location == "genomes":
            data["data"]["datasets"]["genomes"] = copy.deepcopy(data["data"]["datasets"]["joint"])
        data["data"]["datasets"][location]["flags"] = list(annotation)
    before = copy.deepcopy(data)
    control = copy.deepcopy(data)
    if location == "variant":
        control["data"]["variant_flags"] = []
    else:
        control["data"]["datasets"][location]["flags"] = []
    baseline = population.evaluate(identity(), control, profile())
    result = population.evaluate(identity(), data, profile())
    assert [r["code"] for r in result["criteria"]] == [expected]
    for row in result["results"]:
        original = outcomes(baseline)[row["code"]]
        assert all(row[key] == original[key] for key in ("status", "metric", "value", "population", "ac", "an"))
        assert "ANNOTAZIONE LoF" in row["reason"]
    assert "ANNOTAZIONE LoF" in result["criteria"][0]["note"]
    assert len(result["warnings"]) == len(set(a.casefold() for a in annotation))
    assert not result["requires_review"] and data == before
    if location == "variant":
        assert result["source_summary"]["variant_flags"] == annotation
    else:
        assert result["evidence"][location]["flags"] == annotation
    assert archive.expand(archive.compact({"population_evidence": result})) == {"population_evidence": result}


@pytest.mark.parametrize("flag", ["new_unknown_flag", "discrepant_frequencies"])
@pytest.mark.parametrize("location", ["variant", "joint"])
def test_mixed_unknown_flags_still_block(location, flag):
    data = packet(.1, .09)
    if location == "variant":
        data["data"]["variant_flags"] = ["lc_lof", flag]
    else:
        data["data"]["datasets"]["joint"]["flags"] = ["lof_flag", flag]
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"] and all(row["status"] == "NOT_EVALUABLE" for row in result["results"])
    assert flag in result["results"][0]["reason"] and result["warnings"]


@pytest.mark.parametrize("change", [{"filters":["unknown_filter"]}, {"filters":["lc_lof"]}, {"an":None},
                                    {"af":.8}, {"unreliable":True}, {"coverage":{"available":True,"adequate":False}}])
def test_functional_flags_never_override_failed_quality_or_missing_counts(change):
    data = packet(.000002, 0)
    data["data"]["variant_flags"] = ["lc_lof"]
    data["data"]["datasets"]["joint"].update(change)
    assert not population.evaluate(identity(), data, profile())["criteria"]


@pytest.mark.parametrize("invalid", [None, "lc_lof", {"lof_flag":True}, [None]])
def test_malformed_dataset_flag_fields_are_not_mistaken_for_annotations(invalid):
    data = packet(.1, .09)
    data["data"]["datasets"]["joint"]["flags"] = invalid
    assert not population.evaluate(identity(), data, profile())["criteria"]


@pytest.mark.parametrize("annotation", [["lc_lof"], ["lof_flag"]])
def test_functional_annotations_keep_qualified_absence_without_fabricated_counts(cases, annotation):
    case = copy.deepcopy(cases[0])
    raw = case["packet"]["data"]
    raw["variant_flags"] = list(annotation)
    raw["flags"] = list(annotation)
    raw["datasets"]["genomes"]["flags"] = list(annotation)
    source = SourceManager().population(case["identity"], attached=raw)
    result = population.evaluate(case["identity"], source, rules.select(case["identity"]))
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET" and row["route"] == "COVERED_ABSENCE"
    assert row["ac"] is None and row["an"] is None and row["value"] is None
    assert result["warnings"] and "ANNOTAZIONE LoF" in result["criteria"][0]["note"]
    raw["variant_flags"].append("lcr")
    source = SourceManager().population(case["identity"], attached=raw)
    assert not population.evaluate(case["identity"], source, rules.select(case["identity"]))["criteria"]


def test_functional_flags_do_not_supply_missing_policy_or_mask_source_errors():
    data = packet(.1, .09)
    data["data"]["variant_flags"] = ["lc_lof"]
    assert not population.evaluate(identity(), data)["criteria"]
    data["status"] = "ERROR"
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"] and "Acquisizione" in result["results"][0]["reason"]


def test_public_flagged_variants_preserve_remaining_blockers():
    fixture = json.loads((Path(__file__).parent / "fixtures/acmg_population/lof_flags_20261124.json").read_text())
    for case in fixture["cases"]:
        selected = case["identity"]
        result = population.evaluate(selected, case["packet"], rules.select(selected))
        expected = {**case["expected_statuses"], **({"PM2": "NOT_MET"} if case["gene"] == "MITF" else {})}
        assert {r["code"]:r["status"] for r in result["results"]} == expected
        assert any("ANNOTAZIONE LoF" in warning for warning in result["warnings"])
        if case["gene"] == "PMS1":
            assert [r["code"] for r in result["criteria"]] == ["BA1"]
            assert outcomes(result)["PM2"]["status"] == "NOT_MET"
            assert "lcr" in result["criteria"][0]["note"]
        if case["gene"] == "N4BP2L1":
            assert not result["criteria"] and "Ereditarietà" in result["results"][0]["reason"]
