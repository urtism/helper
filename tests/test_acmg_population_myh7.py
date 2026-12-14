"""MYH7 is the reusable population-policy reference, not a full VCEP classifier."""
import copy
import json
from pathlib import Path
import sqlite3

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_population_validation import compare_references
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_classification import combine
from test_acmg_classification import selected
from test_acmg_population import outcomes
from test_pvs1_store import indexed


REFERENCE = Path(__file__).parent / "fixtures/acmg_population/myh7_reference.json"


@pytest.fixture(autouse=True)
def bundled(monkeypatch, tmp_path):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "public-evidence.sqlite"))


def identity():
    return dict(assembly="GRCh38", chromosome="14", position=23429278, reference="C", alternate="T",
                gene="HGNC:7577", disease="MONDO:0005045", inheritance=["AUTOSOMAL_DOMINANT"])


def packet(ac=1, an=120000, *, faf=0, others=None):
    groups = {name: dict(id=name, ac=0, an=200000, af=0) for name in
              ("afr", "amr", "eas", "mid", "nfe", "sas", "asj", "fin", "remaining")}
    groups["nfe"].update(ac=ac, an=an, af=ac / an)
    for name, (count, total) in (others or {}).items():
        groups[name] = dict(id=name, ac=count, an=total, af=count / total)
    total_ac, total_an = sum(row["ac"] for row in groups.values()), sum(row["an"] for row in groups.values())
    joint = dict(presence="PRESENT", filters=[], flags=[], ac=total_ac, an=total_an,
        af=total_ac / total_an, populations=list(groups.values()), ac_hom=0, ac_hemi=0,
        grpmax_faf95=faf, grpmax_faf95_population="nfe", coverage={})
    return dict(status="AVAILABLE", data=dict(release="4.1.1", datasets=dict(joint=joint)))


def evaluate(data, source=None):
    return population.evaluate(identity(), data, source or rules.select(identity()))


def pm2(data, source=None):
    return outcomes(evaluate(data, source))["PM2"]


def joint(data):
    return data["data"]["datasets"]["joint"]


def test_exact_hcm_dcm_contexts_source_and_applicability_are_pinned():
    for disease in ("MONDO:0005045", "MONDO:0005021"):
        chosen = {**identity(), "disease": disease}
        source = rules.select(chosen)
        assert source["version"] == "2.0" and source["parameters"]["cspec_id"] == "GN002"
        assert source["source"].endswith("GN002?version=2.0")
        assert source["parameters"]["applicability"]
        summary = rules.policy_summary(chosen, source)
        assert summary["panel_name"] == "Cardiomyopathy Expert Panel"
        assert summary["cspec_id"] == "GN002" and summary["version"] == "2.0"
        assert summary["criteria"] == ["BA1", "BS1", "PM2"]
    for extra in (dict(disease="MONDO:9999999"), dict(inheritance=["AUTOSOMAL_RECESSIVE"])):
        chosen = {**identity(), **extra}
        source = rules.select(chosen)
        assert source["policy_type"] == "LOCAL_STANDARD"
        assert source["criteria"]["PM2"]["threshold"] == .0001  # No borrowed MYH7 cutoffs.
        assert "BA1" not in source["criteria"]


@pytest.mark.parametrize("faf,code", [(.001, "BA1"), (.000999999, "BS1"), (.0001, "BS1"), (.000099999, None)])
def test_benign_thresholds_use_inclusive_official_faf_boundaries(faf, code):
    result = evaluate(packet(ac=500, an=200000, faf=faf))
    assert [row["code"] for row in result["criteria"]] == ([code] if code else [])
    if code == "BA1":
        assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    result = evaluate(packet(ac=100, an=9999, faf=faf))
    assert not result["criteria"]


@pytest.mark.parametrize("ac,an", [(1, 120000), (2, 160000), (3, 195000), (4, 230000)])
def test_explicit_count_table_and_upper_bound_both_support_pm2(ac, an):
    row = pm2(packet(ac, an))
    assert row["status"] == "MET" and row["strength"] == "SUPPORTING"
    assert row["metric"] == "AF_UPPER95" and row["value"] <= .00004
    calc = row["calculation"]
    assert calc["method"] == "CLOPPER_PEARSON_ONE_SIDED"
    assert calc["count_route"]["matched"] == dict(maximum_ac=ac, minimum_an=an)
    assert calc["activation_route"] == "COUNT_TABLE_AND_UPPER_CI"


def test_ci_can_support_rarity_outside_the_sufficient_count_table():
    row = pm2(packet(1, 119999))
    assert row["status"] == "MET"
    assert row["calculation"]["count_route"]["status"] == "NOT_MET"
    assert row["calculation"]["activation_route"] == "UPPER_CI"


def test_small_an_and_zero_faf_cannot_replace_the_upper_bound():
    row = pm2(packet(1, 20000))
    assert row["calculation"]["observed_af"] == .00005
    assert row["status"] == "NOT_MET" and row["value"] > .00004
    assert pm2(packet(1, 9999))["status"] == "NOT_EVALUABLE"


def test_highest_observed_af_is_selected_with_conservative_ties():
    row = pm2(packet(1, 120000, others={"eas": (1, 30000)}))
    assert row["population"] == "eas" and row["status"] == "NOT_MET"
    row = pm2(packet(2, 240000, others={"eas": (1, 120000)}))
    assert row["population"] == "eas"  # Equal AF: smaller AN has larger uncertainty.
    assert row["status"] == "MET"
    assert row["calculation"]["count_route"]["status"] == "NOT_MET"  # Two observed ancestries.


@pytest.mark.parametrize("name", ["asj", "fin", "remaining", "ami"])
def test_excluded_positive_observations_require_review_even_when_ci_is_low(name):
    row = pm2(packet(1, 120000, others={name: (1, 200000)}))
    assert row["status"] == "NOT_EVALUABLE"
    assert row["calculation"]["excluded_observations"] == {name: 1}


def test_alias_and_optional_no_calls_have_explicit_audit_semantics():
    data = packet()
    groups = joint(data)["populations"]
    next(row for row in groups if row["id"] == "remaining")["id"] = "oth"
    groups.append(dict(id="ami", ac=0, an=0, af=None))
    row = pm2(data)
    assert row["status"] == "MET"
    assert row["calculation"]["optional_populations_without_calls"] == ["ami"]
    groups[-1]["ac"] = False
    assert pm2(data)["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("problem", ["missing", "unknown", "duplicate", "alias_duplicate", "bad_af", "hidden_ac", "excess_an"])
def test_missing_ambiguous_or_incoherent_ancestry_data_fails_closed(problem):
    data = packet()
    groups = joint(data)["populations"]
    if problem == "missing":
        groups.pop(0)
    elif problem == "unknown":
        groups.append(dict(id="future_group", ac=0, an=10, af=0))
    elif problem == "duplicate":
        groups.append(copy.deepcopy(groups[0]))
    elif problem == "alias_duplicate":
        groups.append(dict(id="oth", ac=0, an=200000, af=0))
    elif problem == "bad_af":
        groups[0]["af"] = .5
    elif problem == "hidden_ac":
        joint(data).update(ac=2, af=2 / joint(data)["an"])
    else:
        groups[0]["an"] = joint(data)["an"]
    assert pm2(data)["status"] == "NOT_EVALUABLE"


def test_overlapping_aggregate_and_sex_rows_are_preserved_but_not_counted_twice():
    data = packet()
    for name in ("", "XX", "XX", "XY", "XY", "nfe_XX", "nfe_XY"):
        joint(data)["populations"].append(dict(id=name, ac=999, an=1000, af=.999))
    result = evaluate(data)
    assert outcomes(result)["PM2"]["status"] == "MET"
    assert result["evidence"]["joint"]["populations"] == joint(data)["populations"]


def test_absence_requires_all_sites_evidence_and_old_singleton_release_is_rejected():
    data = packet(0, 200000)
    joint(data)["coverage"] = dict(adequate=True)
    assert pm2(data)["status"] == "NOT_EVALUABLE"
    joint(data).update(absence_evaluable=True, absence_source="synthetic verified all-sites AN")
    assert pm2(data)["status"] == "MET"
    data["data"]["release"] = "2.1.1"
    assert not evaluate(data)["criteria"]


def test_upper_bound_engine_does_not_hardcode_myh7_identifiers():
    source = copy.deepcopy(rules.select(identity()))
    source.update(id="synthetic-other-gene", gene="HGNC:1", disease="MONDO:1")
    chosen = {**identity(), "gene": "HGNC:1", "disease": "MONDO:1"}
    assert population.evaluate(chosen, packet(), source)["criteria"][0]["code"] == "PM2"


def test_automatic_views_share_one_cached_allele_across_hcm_and_dcm(monkeypatch):
    data, reads = packet(), []
    def cached(self, identity, attached=None, fetch=False):
        assert fetch is False
        reads.append(identity)
        return data
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular analysis"))
    reader = PopulationReader()
    for disease in ("MONDO:0005045", "MONDO:0005021"):
        result = reader.apply(dict(identity={**identity(), "disease": disease}, assessment=combine([])))
        assert result["assessment"]["criteria"][0]["code"] == "PM2"
        assert result["population"]["profile_id"]
    assert len(reads) == 1
    joint(data).update(filters=["discrepant_frequencies"])
    changed = PopulationReader().apply(dict(identity=identity(), assessment=combine([])))
    assert not changed["assessment"]["criteria"]
    assert changed["population"]["results"][2]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("change", [
    dict(confidence=.975), dict(confidence_method="NORMAL"), dict(population_selection="MAX_UPPER_CI"),
    dict(populations=["nfe", "nfe"]), dict(excluded_populations_require_absence=["nfe"]),
    dict(population_aliases={"nfe": "remaining"}), dict(optional_absence_populations=["asj"]),
    dict(count_routes=[dict(maximum_ac=True, minimum_an=120000)]),
    dict(maximum_threshold=.00005, maximum_operator="<"),
])
def test_incomplete_or_unsupported_confidence_contracts_are_rejected(change):
    source = copy.deepcopy(rules.select(identity()))
    source["criteria"]["PM2"].update(change)
    with pytest.raises(ValueError):
        rules.validate(source)


def test_five_real_public_cases_replay_with_discordance_and_quality_limits_visible():
    fixture = json.loads(REFERENCE.read_text())
    for case in fixture["cases"]:
        result = population.evaluate(case["identity"], case["packet"], rules.select(case["identity"]))
        expected = case["expected_current"]
        assert [row["code"] for row in result["criteria"]] == expected["codes"], case["name"]
        assert {row["code"]: row["status"] for row in result["results"]} == expected["statuses"], case["name"]
    report = compare_references(fixture)
    assert report["counts"] == dict(CONCORDANT=4, DISCORDANT=1)
    for case, row in zip(fixture["cases"], report["cases"]):
        assert row["comparison"] == case["expected_current"]["comparison"]
    discordant = next(row for row in report["cases"] if row["comparison"] == "DISCORDANT")
    assert discordant["expected_population_codes"] == ["PM2"]
    assert discordant["outcomes"][2]["population"] == "eas"
    assert discordant["outcomes"][2]["value"] > .00004


def test_myh7_public_pm2_can_be_saved_reloaded_and_invalidated_without_pvs1(selected, monkeypatch):
    _, database, payload = selected
    case = next(case for case in json.loads(REFERENCE.read_text())["cases"] if case["reference"]["variation_id"] == 14087)
    allele = case["identity"]
    metadata = dict(fields={"HGNC_ID": "HGNC:7577", "Gene": "MYH7"})
    with sqlite3.connect(database) as db:
        db.execute("UPDATE variants SET chromosome='chr14',position=23429278 WHERE id=1")
        db.execute("UPDATE annotations SET gene='MYH7',transcript='NM_000257.4',consequence='missense_variant',metadata_json=? WHERE id=7", (json.dumps(metadata),))
    annotation = dict(id=7, gene="MYH7", transcript="NM_000257.4", consequence="missense_variant", metadata=metadata)
    detail = dict(reference_build="GRCh38", chromosome="chr14", position=23429278, reference="C", alternate="T", annotations=[annotation])
    monkeypatch.setattr(api, "_selected_annotation", lambda payload: (detail, annotation))
    payload.update(transcript="NM_000257.4", context_id="context-" + digest(dict(annotation_id=7, gene=allele["gene"], disease=allele["disease"]))["value"][:24],
        interpretation_context=dict(gene=dict(identifier=allele["gene"], label="MYH7"), disease=dict(identifier=allele["disease"]), inheritance_modes=allele["inheritance"]))
    def cached(self, identity, attached=None, fetch=False):
        assert not fetch
        assert identity["gene"] == "HGNC:7577" and identity["position"] == 23429278
        return copy.deepcopy(case["packet"])
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No PVS1 recalculation"))
    monkeypatch.setattr(acmg_molecular_impact, "analyze_transcripts", lambda *a, **k: pytest.fail("No reference analysis"))
    evaluated = api.evaluate_population(payload)
    assert evaluated["criteria"][0]["code"] == "PM2"
    request = {**payload, "criteria": evaluated["criteria"], "signature": api.load_classification(payload)["signature"]}
    saved = api.save_classification(request)["saved"]
    audit = saved["assessment"]["population_evidence"]
    assert audit["profile"]["version"] == "2.0"
    assert audit["results"][2]["calculation"]["method"] == "CLOPPER_PEARSON_ONE_SIDED"
    assert not api.load_classification(payload)["needs_review"]
    changed = copy.deepcopy(rules.select(allele))
    changed["version"] = "synthetic-updated"
    monkeypatch.setattr(rules, "select", lambda identity: changed)
    assert api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**request, "expected_revision": 1})
