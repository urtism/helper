"""Regional annotations: benign frequency evidence with warnings, guarded rarity."""
import copy

import pytest

from helper_next.core import acmg_population as population, acmg_population_flags as flags
from helper_next.core import acmg_evidence_store as archive
from test_acmg_population import identity, outcomes, packet, profile
from test_acmg_population_discrepancy import discrepant
from test_acmg_population_coverage_fallback import coverage_case
from test_acmg_population_absence import cases, isolated
from helper_next.core.acmg_sources import SourceManager
from helper_next.core import acmg_population_rules as rules


def annotate(data, location, annotations):
    if location == "variant":
        data["data"]["variant_flags"] = annotations
    else:
        rows = data["data"]["datasets"]
        if location not in rows:
            rows[location] = copy.deepcopy(rows["joint"])
        rows[location]["flags"] = annotations


@pytest.mark.parametrize("annotations", [["lcr"], ["segdup"], ["LCR", "SEGDUP"], ["lcr", "lc_lof"]])
@pytest.mark.parametrize("location", ["variant", "joint", "exomes", "genomes"])
@pytest.mark.parametrize("af,faf,expected", [(.1, .09, "BA1"), (.002, .0015, "BS1"), (.000002, 0, None)])
def test_regional_flags_preserve_benign_numerics_and_never_activate_pm2(annotations, location, af, faf, expected):
    data = packet(af, faf)
    annotate(data, location, annotations)
    before = copy.deepcopy(data)
    baseline = copy.deepcopy(data)
    annotate(baseline, location, [])
    control = population.evaluate(identity(), baseline, profile())
    result = population.evaluate(identity(), data, profile())
    assert [r["code"] for r in result["criteria"]] == ([expected] if expected else [])
    for code in ("BA1", "BS1"):
        row, previous = outcomes(result)[code], outcomes(control)[code]
        assert all(row.get(key) == previous.get(key) for key in ("status", "value", "metric", "ac", "an", "population"))
    pm2 = outcomes(result)["PM2"]
    if expected:
        assert pm2["status"] == "NOT_MET"
        assert pm2["calculation"]["frequency_before_quality"]["quality_checks_required_for_activation"] is False
    else:
        assert pm2["status"] == "NOT_EVALUABLE" and "mappabilità" in pm2["reason"]
        assert "sola copertura" in pm2["reason"]
        assert pm2["calculation"]["frequency_before_quality"]["status"] == "MET"
    assert any(w.startswith(flags.REGIONAL_WARNING_PREFIX) for w in result["warnings"])
    assert all("REGIONE COMPLESSA" in r["reason"] for r in result["results"])
    if expected:
        assert "REGIONE COMPLESSA" in result["criteria"][0]["note"]
    assert not result["requires_review"] and data == before
    assert archive.expand(archive.compact({"population_evidence": result})) == {"population_evidence": result}


@pytest.mark.parametrize("region", ["lcr", "segdup"])
@pytest.mark.parametrize("location", ["variant", "joint", "genomes"])
@pytest.mark.parametrize("change", [{"filters": ["unknown_filter"]}, {"filters": ["lcr"]}, {"flags": ["segdup", "unknown_flag"]},
                                    {"an": None}, {"af": .9}, {"unreliable": True}])
def test_region_warning_never_overrides_other_quality_failures(region, location, change):
    data = packet(.1, .09)
    annotate(data, location, [region])
    data["data"]["datasets"]["joint"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert all(row["status"] == "NOT_EVALUABLE" for row in result["results"])


@pytest.mark.parametrize("factory,expected", [(discrepant, "BA1"), (coverage_case, "BA1")])
@pytest.mark.parametrize("location", ["variant", "joint", "genomes"])
@pytest.mark.parametrize("region", ["lcr", "segdup"])
def test_region_policy_keeps_existing_dataset_selection_and_warnings(factory, expected, location, region):
    data = factory()
    baseline = population.evaluate(identity(), data, profile())
    annotate(data, location, [region])
    result = population.evaluate(identity(), data, profile())
    row, previous = outcomes(result)[expected], outcomes(baseline)[expected]
    assert row["status"] == "MET"
    assert all(row[key] == previous[key] for key in ("dataset", "value", "ac", "an", "population"))
    assert set(baseline["warnings"]) < set(result["warnings"])
    assert outcomes(result)["PM2"]["status"] == "NOT_MET"


def test_regional_annotations_do_not_replace_pinned_vcep_dataset_or_review():
    data = discrepant()
    annotate(data, "variant", ["segdup"])
    source = profile()
    source["criteria"]["BA1"]["dataset_by_release"] = {"synthetic": "genomes"}
    result = population.evaluate(identity(), data, source)
    assert outcomes(result)["BA1"]["dataset"] == "genomes"
    assert outcomes(result)["BA1"]["status"] == "NOT_MET"
    source["criteria"]["BS1"]["requires_source_review"] = True
    source["parameters"]["source_digest"] = "synthetic-review-only"
    result = population.evaluate(identity(), data, source)
    assert not result["criteria"] and "documentare" in outcomes(result)["BS1"]["reason"]


@pytest.mark.parametrize("region", ["lcr", "segdup"])
@pytest.mark.parametrize("location", ["variant", "genomes"])
def test_adequate_regional_coverage_does_not_remove_mapping_uncertainty(cases, region, location):
    case = copy.deepcopy(cases[0])
    annotate(case["packet"], location, [region])
    raw = case["packet"]["data"]
    source = SourceManager().population(case["identity"], attached=raw)
    result = population.evaluate(case["identity"], source, rules.select(case["identity"]))
    row = outcomes(result)["PM2"]
    assert row["status"] == "NOT_EVALUABLE" and "mappabilità" in row["reason"]
    assert row["value"] is None and row["ac"] is None and row["an"] is None
    assert not result["criteria"]
