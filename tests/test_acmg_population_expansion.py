"""First reviewed backlog tranche: SCID, PAH, Bernard-Soulier and CYP1B1.

Counts are synthetic; thresholds/source fingerprints are from released CSpec.
"""
import copy
import importlib.util
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_evaluation
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_classification import combine
from helper_next.core.acmg_population_automatic import PopulationReader
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet, joint


# Independently asserted source table: gene, disease, namespace, BA1, BS1, PM2.
SCID = [
    ("HGNC:186", "MONDO:0007064", "GN114", .00721, .00161, .0001742),
    ("HGNC:17642", "MONDO:0011225", "GN116", .00346, .00078, .00003266),
    ("HGNC:6024", "MONDO:0012163", "GN119", .00566, .00126, .00004129),
    ("HGNC:6193", "MONDO:0010938", "GN121", .00447, .001, .000115),
    ("HGNC:9831", "MONDO:0000572", "GN123", .00872, .00195, .000102),
    ("HGNC:9832", "MONDO:0000573", "GN124", .00872, .00195, .0000588),
]
AF_PROFILES = [
    ("HGNC:8582", "MONDO:0009861", "GN006", .015, .002, .0002),
    ("HGNC:4439", "MONDO:0009276", "GN079", .001, .0005, .0001114),
    ("HGNC:4440", "MONDO:0009276", "GN082", .001, .0005, .00006517),
    ("HGNC:4444", "MONDO:0009276", "GN083", .001, .0007, .0000329),
    ("HGNC:2597", "MONDO:0800472", "GN104", .05, .01, .0005),
]


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "evidence.sqlite"))


def context(case):
    return {**identity("AUTOSOMAL_RECESSIVE"), "gene": case[0], "disease": case[1]}


def evaluate(case, data):
    selected = context(case)
    return population.evaluate(selected, data, rules.select(selected), policy_coverage=rules.coverage(selected))


@pytest.mark.parametrize("case", SCID + AF_PROFILES)
def test_new_profiles_keep_exact_source_context_and_ui_descriptor(case):
    selected = context(case)
    source = rules.select(selected)
    assert source["policy_type"] == "VCEP"
    assert source["parameters"]["cspec_id"] == case[2]
    assert source["parameters"]["source_verified_on"] == "2026-11-18"
    assert source["criteria"]["BA1"]["threshold"] == case[3]
    assert source["criteria"]["BS1"]["threshold"] == case[4]
    assert source["criteria"]["PM2"]["threshold"] == case[5]
    summary = rules.policy_summary(selected, source)
    assert summary["cspec_id"] == case[2] and summary["criteria"] == ["BA1", "BS1", "PM2"]
    assert summary["panel_name"] != "VCEP"
    for change in (dict(disease="MONDO:9999999"), dict(inheritance=["AUTOSOMAL_DOMINANT"])):
        assert rules.select({**selected, **change})["policy_type"] == "LOCAL_STANDARD"
    future = packet(10000, 100000, faf=.02)
    future["data"]["release"] = "unreviewed"
    assert not evaluate(case, future)["criteria"]


@pytest.mark.parametrize("case", SCID)
def test_scid_uses_strict_faf_thresholds_and_no_homozygotes(case):
    for faf, expected in [(case[3], "BS1"), (case[3] + 1e-10, "BA1"),
                          (case[4], None), (case[4] + 1e-10, "BS1")]:
        result = evaluate(case, packet(10000, 100000, faf=faf))
        assert [row["code"] for row in result["criteria"]] == ([expected] if expected else [])
    data = packet(1000, 1000000, faf=case[5])
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_MET"
    joint(data)["grpmax_faf95"] = case[5] - 1e-10
    rare = evaluate(case, data)
    assert [row["code"] for row in rare["criteria"]] == ["PM2"]
    assert rare["criteria"][0]["strength"] == "SUPPORTING"
    assert outcomes(rare)["PM2"]["metric"] == "FAF95"
    joint(data)["ac_hom"] = 1
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_MET"
    joint(data)["ac_hom"] = None
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("case", AF_PROFILES)
def test_af_profiles_preserve_inclusive_benign_boundaries_and_pm2_metric(case):
    result = evaluate(case, packet(10000, 100000, faf=case[3]))
    assert [row["code"] for row in result["criteria"]] == ["BA1"]
    result = evaluate(case, packet(10000, 100000, faf=case[4]))
    assert [row["code"] for row in result["criteria"]] == ["BS1"]
    assert not evaluate(case, packet(10000, 100000, faf=case[4] - 1e-10))["criteria"]
    result = evaluate(case, packet(1, 1000000, faf=0))
    assert result["criteria"][0]["code"] == "PM2"
    assert outcomes(result)["PM2"]["metric"] == "AF"
    # An observed high AF is not made rare by zero lower FAF.
    assert outcomes(evaluate(case, packet(100, 100000, faf=0)))["PM2"]["status"] == "NOT_MET"


@pytest.mark.parametrize("case", AF_PROFILES)
def test_af_pm2_exact_boundary_founder_groups_incomplete_counts_and_small_an(case):
    # Every table cutoff is representable exactly as an integer AC/AN ratio.
    an = 100000000
    ac = round(case[5] * an)
    data = packet(ac, an, faf=0)
    expected = "NOT_MET" if case[2] == "GN006" else "MET"
    assert outcomes(evaluate(case, data))["PM2"]["status"] == expected
    assert outcomes(evaluate(case, packet(ac + 1, an, faf=0)))["PM2"]["status"] == "NOT_MET"
    for data in [packet(1, 1000000, others={"asj": (1, 1000)}), packet(1, 1000000, others={"fin": (1, 1000)})]:
        assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_MET"
    data = packet(1, 1000000)
    joint(data)["populations"].pop(0)
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"
    data = packet(0, 1000000)
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_EVALUABLE"
    data = packet(1, 1000000)
    joint(data)["populations"][0].update(ac=0, an=1999, af=0)
    # CYP1B1 explicitly requires 2,000 alleles; the other four sources do not.
    expected = "NOT_EVALUABLE" if case[2] == "GN104" else "MET"
    assert outcomes(evaluate(case, data))["PM2"]["status"] == expected


@pytest.mark.parametrize("where", ["ancestry", "exomes", "genomes", "exomes_ancestry", "genomes_ancestry"])
def test_zero_joint_homozygotes_cannot_hide_an_explicit_conflicting_observation(where):
    case = SCID[0]
    data = packet(1, 200000, faf=0)
    if where == "ancestry":
        joint(data)["populations"][0]["ac_hom"] = 1
    elif where.endswith("_ancestry"):
        name = where.split("_")[0]
        data["data"]["datasets"][name] = copy.deepcopy(joint(data))
        data["data"]["datasets"][name]["populations"][0]["ac_hom"] = 1
    else:
        data["data"]["datasets"][where] = {**copy.deepcopy(joint(data)), "ac_hom": 1}
    assert outcomes(evaluate(case, data))["PM2"]["status"] == "NOT_MET"
    assert joint(data)["ac_hom"] == 0  # The source packet is never modified.


def test_cyp1b1_preserves_minimum_ac_and_an_in_the_faf_supporting_group():
    case = AF_PROFILES[-1]
    data = packet(4, 2000, faf=.001)
    result = evaluate(case, data)
    assert outcomes(result)["BA1"]["status"] == outcomes(result)["BS1"]["status"] == "NOT_EVALUABLE"
    assert "AC insufficiente" in outcomes(result)["BS1"]["reason"]
    data = packet(200, 1999, faf=.05)
    assert outcomes(evaluate(case, data))["BA1"]["status"] == "NOT_EVALUABLE"


def test_missing_faf_uses_existing_reconstruction_with_genotype_guard_intact():
    data = packet(1, 200000, faf=None)
    joint(data)["grpmax_faf95_population"] = None
    row = outcomes(evaluate(SCID[0], data))["PM2"]
    assert row["status"] == "MET" and row["faf_source"] == "RECONSTRUCTED"
    joint(data)["ac_hom"] = 1
    assert outcomes(evaluate(SCID[0], data))["PM2"]["status"] == "NOT_MET"


def test_vcep_genotype_guard_and_automatic_views_reuse_cached_allele(monkeypatch):
    selected = context(SCID[0])
    source = rules.select(selected)
    assert source["policy_type"] == "VCEP" and source["criteria"]["PM2"]["maximum_homozygotes"] == 0
    calls = []
    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False
        calls.append(identity)
        return packet(1, 200000, faf=0)
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular rerun"))
    reader = PopulationReader()
    for case in SCID + AF_PROFILES:
        automatic = reader.apply(dict(identity=context(case), assessment=combine([])))
        assert automatic["assessment"]["criteria"][0]["code"] == "PM2"
    assert len(calls) == 1


def test_todo_is_current_and_covers_every_ruleset_without_false_release_or_mode_promises():
    path = Path(__file__).parents[1] / "scripts/build_acmg_population_vcep_todo.py"
    spec = importlib.util.spec_from_file_location("vcep_todo", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    text = (Path(__file__).parents[1] / "docs/ACMG_POPULATION_VCEP_TODO.md").read_text()
    assert text == module.build()
    assert "153 profili eseguibili" in text
    catalog = json.loads((rules.RESOURCES / "acmg_population_vcep_catalog.json").read_text())
    for entry in catalog["entries"]:
        assert f"`{entry['ruleset']}`" in text
    assert "ereditarietà con fonte esplicita" in text
    assert "JSON riaperto" in text
