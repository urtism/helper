"""Remove HELPER sample-size gates without bypassing source QC or VCEP rules."""
import copy
import json

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core.acmg_population_chart import build
from test_acmg_population import identity, outcomes
from test_acmg_population_absence import isolated
from test_acmg_population_lynch import CASES, chosen
from test_acmg_population_myh7 import packet, joint


def small_mid(ac=0, an=316):
    data = packet(1, 120000, others={"mid": (ac, an)})
    joint(data)["coverage"] = dict(available=True, adequate=True, mean=32, over_20=.97)
    # Independent datasets use their own immutable source facts, not pooled AN.
    data["data"]["datasets"].update(exomes=copy.deepcopy(joint(data)), genomes=copy.deepcopy(joint(data)))
    return data


@pytest.mark.parametrize("case", CASES)
def test_lynch_small_valid_mid_does_not_block_dataset_or_pm2(case):
    data = small_mid()
    original = copy.deepcopy(data)
    context = chosen(case)
    profile = rules.select(context)
    assert all(rule["minimum_an"] == 1 for rule in profile["criteria"].values())
    result = population.evaluate(context, data, profile)
    assert outcomes(result)["PM2"]["status"] == "MET"
    assert all(source["quality"]["PM2"]["status"] == "PASS" for source in build(result)["datasets"])
    assert not result["warnings"]
    assert data == original


def test_small_mid_observation_above_threshold_is_audited_as_warning():
    context = chosen(CASES[2])
    result = population.evaluate(context, small_mid(ac=1), rules.select(context))
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET" and row["population"] == "total"
    fact = next(f for f in row["calculation"]["population_exceedances"] if f["population"] == "mid")
    assert (fact["ac"], fact["an"]) == (1, 316)
    assert fact["af"] == pytest.approx(1 / 316)


@pytest.mark.parametrize("case", CASES)
def test_lynch_benign_small_cohort_still_requires_founder_review(case):
    context = chosen(case)
    data = packet(100, 1000, faf=.01)
    profile = rules.select(context)
    pending = population.evaluate(context, data, profile)
    assert outcomes(pending)["BA1"]["status"] == "NOT_EVALUABLE"
    assert "fondatrice" in outcomes(pending)["BA1"]["reason"]
    review = dict(key=reviews.review_key(context, profile), state="NOT_FOUNDER",
                  reference="Synthetic software test", note="Synthetic review")
    result = population.evaluate(context, data, profile, founder_review=review)
    assert outcomes(result)["BA1"]["status"] == "MET"
    assert (outcomes(result)["BA1"]["ac"], outcomes(result)["BA1"]["an"]) == (100, 1000)


def test_local_bs1_and_total_af_pm2_have_no_generic_an_minimum():
    context = identity()
    source = rules.select(context)
    assert source["criteria"]["BS1"]["minimum_an"] == source["criteria"]["PM2"]["minimum_an"] == 1
    # General BA1 retains the explicit ClinGen SVI requirement.
    assert source["criteria"]["BA1"]["minimum_an"] == 2000
    result = population.evaluate(context, packet(100, 1000, faf=.09), source)
    assert outcomes(result)["BS1"]["status"] == "MET"
    assert outcomes(result)["BA1"]["status"] == "NOT_EVALUABLE"
    # The total is used; a higher ancestry frequency is retained as a warning.
    result = population.evaluate(context, packet(1, 1000, faf=0), source)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["value"] <= pm2["threshold"]
    assert pm2["calculation"]["population_exceedances"]


@pytest.mark.parametrize("an,af", [(0, None), (None, None), (-1, 0), (316, .5)])
def test_removing_minimum_never_repairs_missing_or_incoherent_counts(an, af):
    context = chosen(CASES[2])
    data = small_mid()
    # Invalid total counts remain blocking in every available dataset.
    for source in data["data"]["datasets"].values():
        source.update(an=an, af=af)
    result = population.evaluate(context, data, rules.select(context))
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("filter_name,explanation", [
    ("AS_VQSR", "VQSR allele-specifico"), ("VQSR", "modello di qualità VQSR"),
    ("RF", "Random Forest"), ("AC0", "non equivale ad assenza affidabile"),
    ("InbreedingCoeff", "eccesso di eterozigoti"), ("unknown_filter", "unknown_filter"),
])
def test_recognized_gnomad_filter_warns_while_unknown_filter_blocks(filter_name, explanation):
    context = chosen(CASES[2])
    data = small_mid(ac=1)
    data["data"]["datasets"]["genomes"]["filters"] = [filter_name]
    before = copy.deepcopy(data)
    result = population.evaluate(context, data, rules.select(context))
    assert result["criteria"][0]["code"] == "PM2"
    unknown = filter_name == "unknown_filter"
    assert outcomes(result)["PM2"]["status"] == "MET"
    genome = next(source for source in build(result)["datasets"] if source["id"] == "genomes")
    assert all(q["status"] == ("BLOCKED" if unknown else "WARNING") and explanation in q["reason"] for q in genome["quality"].values())
    assert data == before


@pytest.mark.parametrize("flag", ["lc_lof", "lof_flag"])
def test_functional_annotation_remains_warning_without_blocking_rarity(flag):
    context = chosen(CASES[2])
    data = small_mid()
    data["data"]["datasets"]["genomes"]["flags"] = [flag]
    result = population.evaluate(context, data, rules.select(context))
    assert outcomes(result)["PM2"]["status"] == "MET"
    genome = next(source for source in build(result)["datasets"] if source["id"] == "genomes")
    assert genome["quality"]["PM2"]["status"] == "WARNING"


@pytest.mark.parametrize("document,minimum", [
    ("GN008", {"BA1": 2000, "BS1": 2000, "PM2": 2000}),  # RUNX1
    ("GN104", {"BA1": 2000, "BS1": 2000, "PM2": 2000}),  # CYP1B1
    ("GN021", {"BA1": 2001, "BS1": 2001, "PM2": 2001}),  # GAA
    ("GN163", {"BA1": 2001, "BS1": 2001, "PM2": 1}),  # DDC: no PM2 AN minimum
    ("GN091", {"BA1": 1, "BS1": 1, "PM2": 2001}),  # IDUA: PM2-only minimum
    ("GN002", {"BA1": 10000, "BS1": 10000, "PM2": 10000}),  # MYH7
])
def test_explicit_source_requirements_are_preserved_per_criterion(document, minimum):
    artifact = json.loads((rules.RESOURCES / "acmg_population_vcep_profiles.json").read_text())
    profiles = [p for p in artifact["profiles"] if p["parameters"]["cspec_id"] == document]
    assert profiles
    for profile in profiles:
        assert {code: rule["minimum_an"] for code, rule in profile["criteria"].items()} == minimum
