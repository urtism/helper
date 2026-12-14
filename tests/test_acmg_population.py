"""Synthetic population policies: clinical context, lower bounds and audit saves."""
import copy
import json

import pytest
from fastapi import HTTPException

from helper_next.api import acmg_calculator as api
from helper_next.core import acmg_evaluation, acmg_molecular_impact
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as registry
from helper_next.core import acmg_classification as scoring
from helper_next.core import acmg_context
from test_acmg_classification import selected
from test_pvs1_store import indexed


@pytest.fixture(autouse=True)
def isolate_shared_evidence(tmp_path, monkeypatch):
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "shared-evidence.sqlite"))


def identity(mode="AUTOSOMAL_DOMINANT", **extra):
    return dict(assembly="GRCh38", chromosome="1", position=1100, reference="C", alternate="T",
                gene="HGNC:1", disease="MONDO:1", inheritance=[mode], **extra)


def profile(mode="AUTOSOMAL_DOMINANT"):
    return dict(id="synthetic-only", gene="HGNC:1", disease="MONDO:1", inheritance=mode,
                validated=True, source="https://example.test/synthetic-not-clinical", version="test-1", gnomad_releases=["synthetic"],
                parameters={"note": "Synthetic testing thresholds, not for clinical use"}, criteria={
        "BA1": dict(threshold=.05, operator=">", metric="FAF95", minimum_an=2000,
                    strength="STAND_ALONE", exceptions_reviewed=True),
        "BS1": dict(threshold=.001, operator=">", metric="FAF95", minimum_an=2000, strength="STRONG"),
        "PM2": dict(threshold=.00001, operator="<", metric="AF", minimum_an=2000,
                    populations=["nfe"], strength="SUPPORTING"),
    })


def packet(af=.002, faf=.0015):
    an = 1000000
    ac = round(af * an)
    group = dict(id="nfe", ac=ac // 2, an=an // 2, af=(ac // 2) / (an // 2))
    joint = dict(presence="PRESENT", ac=ac, an=an, af=ac / an, filters=[], flags=[], populations=[group],
                 grpmax_faf95=faf, grpmax_faf95_population="nfe", ac_hom=0, ac_hemi=0, coverage={})
    return dict(status="AVAILABLE", data=dict(release="synthetic", source_url="https://example.test/allele",
                                              datasets=dict(joint=joint)))


def outcomes(result):
    return {row["code"]: row for row in result["results"]}


def test_faf_activates_benign_codes_and_ba1_supersedes_bs1():
    result = population.evaluate(identity(), packet(.1, .09), profile())
    assert [row["code"] for row in result["criteria"]] == ["BA1"]
    assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    assert scoring.combine(result["criteria"])["classification"] == "BENIGN"
    assert result["evidence"]["joint"]["grpmax_faf95"] == .09
    result = population.evaluate(identity(), packet(), profile())
    assert [row["code"] for row in result["criteria"]] == ["BS1"]


def test_high_observed_af_does_not_replace_lower_faf():
    result = population.evaluate(identity(), packet(.002, .0005), profile())
    assert not result["criteria"]
    assert all(row["status"] == "NOT_MET" for row in result["results"])


def test_pm2_uses_observed_rarity_not_zero_faf():
    result = population.evaluate(identity(), packet(.002, 0), profile())
    assert outcomes(result)["PM2"]["status"] == "NOT_MET" and not result["criteria"]
    result = population.evaluate(identity(), packet(.000002, 0), profile())
    assert [row["code"] for row in result["criteria"]] == ["PM2"]
    assert result["criteria"][0]["strength"] == "SUPPORTING"
    assert result["criteria"][0]["origin"] == "POPULATION_EVALUATED"


def test_exact_boundary_operators_and_grey_zone():
    source = profile()
    result = population.evaluate(identity(), packet(.002, .001), source)
    assert not result["criteria"]
    source["criteria"]["BS1"]["operator"] = ">="
    assert population.evaluate(identity(), packet(.002, .001), source)["criteria"][0]["code"] == "BS1"
    result = population.evaluate(identity(), packet(.00001, 0), profile())
    assert outcomes(result)["PM2"]["status"] == "NOT_MET"


def test_missing_profile_never_invents_thresholds_even_for_common_alleles():
    result = population.evaluate(identity(), packet(.1, .09))
    assert not result["criteria"]
    assert all(row["status"] == "NOT_EVALUABLE" for row in result["results"])


@pytest.mark.parametrize("change", [
    {"filters": ["unknown_filter"]}, {"flags": ["discrepant_frequencies"]}, {"filters": None},
    {"ac": None}, {"an": 0}, {"af": .5}, {"presence": "NOT_OBSERVED"},
])
def test_bad_joint_quality_and_counts_block_all_criteria(change):
    data = packet(.000002, 0)
    data["data"]["datasets"]["joint"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert all(row["status"] == "NOT_EVALUABLE" for row in result["results"])


def test_faf_must_use_its_own_population_and_have_sufficient_an():
    data = packet()
    joint = data["data"]["datasets"]["joint"]
    joint["populations"].append(dict(id="afr", ac=1, an=1000, af=.001))
    joint["grpmax_faf95_population"] = "afr"
    joint["grpmax_faf95"] = .0009
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["BS1"]["status"] == "NOT_EVALUABLE"
    assert "AN insufficiente" in outcomes(result)["BS1"]["reason"]
    joint["grpmax_faf95_population"] = "missing"
    assert outcomes(population.evaluate(identity(), data, profile()))["BS1"]["status"] == "NOT_EVALUABLE"


def test_pm2_checks_each_required_population_and_never_ignores_missing_groups():
    source = profile()
    source["criteria"]["PM2"]["populations"].append("afr")
    result = population.evaluate(identity(), packet(.000002, 0), source)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    data = packet(.000002, 0)
    data["data"]["datasets"]["joint"]["populations"][0].update(ac=2, an=100000, af=.00002)
    assert outcomes(population.evaluate(identity(), data, profile()))["PM2"]["status"] == "NOT_MET"


def test_no_joint_fallback_and_separate_observation_blocks_rarity():
    data = packet(.000002, 0)
    data["data"]["datasets"]["exomes"] = copy.deepcopy(packet(.01, .009)["data"]["datasets"]["joint"])
    assert not population.evaluate(identity(), data, profile())["criteria"]
    data["data"]["datasets"].pop("joint")
    assert not population.evaluate(identity(), data, profile())["criteria"]


def test_not_found_and_coverage_alone_are_not_verified_absence():
    data = packet(0, 0)
    data["data"]["datasets"]["joint"]["coverage"] = {"adequate": True}
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    data["data"]["datasets"]["joint"].update(absence_evaluable=True, absence_source="synthetic all-sites AN")
    assert population.evaluate(identity(), data, profile())["criteria"][0]["code"] == "PM2"
    data["data"]["datasets"]["joint"]["presence"] = "NOT_OBSERVED"
    assert not population.evaluate(identity(), data, profile())["criteria"]


@pytest.mark.parametrize("mode", ["AUTOSOMAL_RECESSIVE", "X_LINKED", "X_LINKED_DOMINANT", "X_LINKED_RECESSIVE"])
def test_inheritance_profiles_do_not_cross_contexts(mode):
    with pytest.raises(ValueError, match="contesto"):
        population.evaluate(identity(mode), packet(), profile())
    selected_identity = identity(mode)
    if mode.startswith("X_LINKED"):
        selected_identity.update(chromosome="X", position=10000000)
    assert population.evaluate(selected_identity, packet(), profile(mode))["criteria"][0]["code"] == "BS1"


@pytest.mark.parametrize("position", [10001, 2781479, 155701383, 156030895])
def test_x_linked_profiles_do_not_apply_to_par(position):
    selected_identity = {**identity("X_LINKED_RECESSIVE"), "chromosome": "X", "position": position}
    result = population.evaluate(selected_identity, packet(), profile("X_LINKED_RECESSIVE"))
    assert not result["criteria"]
    assert "pseudoautosomica" in result["results"][0]["reason"]


def test_x_specific_genotype_constraints_and_unavailable_sex_counts():
    selected_identity = {**identity("X_LINKED_RECESSIVE"), "chromosome": "X", "position": 10000000}
    source, data = profile("X_LINKED_RECESSIVE"), packet(.000002, 0)
    source["criteria"]["PM2"]["maximum_hemizygotes"] = 0
    data["data"]["datasets"]["joint"]["ac_hemi"] = 1
    assert outcomes(population.evaluate(selected_identity, data, source))["PM2"]["status"] == "NOT_MET"
    source["criteria"]["BS1"]["requires_sex_specific"] = True
    result = population.evaluate(selected_identity, packet(), source)
    assert outcomes(result)["BS1"]["status"] == "NOT_EVALUABLE"


def test_gene_disease_and_variant_exclusions_are_exact():
    source = profile()
    source["excluded_alleles"] = ["GRCh38|1|1100|C|T"]
    result = population.evaluate(identity(), packet(.1, .09), source)
    assert all(row["status"] == "EXCLUDED" for row in result["results"])
    with pytest.raises(ValueError):
        population.evaluate({**identity(), "disease": "MONDO:2"}, packet(), source)


def test_registry_selects_exact_reviewed_profile_and_rejects_ambiguity(tmp_path, monkeypatch):
    path = tmp_path / "policies.json"
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(path))
    path.write_text(json.dumps(dict(schema_version=1, profiles=[profile()])))
    assert registry.select(identity())["id"] == "synthetic-only"
    assert registry.select(identity("AUTOSOMAL_RECESSIVE")) is None
    path.write_text(json.dumps(dict(schema_version=1, profiles=[profile(), profile()])))
    with pytest.raises(ValueError, match="ambiguità"):
        registry.select(identity())


@pytest.mark.parametrize("mutate", [
    lambda value: value.update(validated=False),
    lambda value: value["criteria"]["BA1"].update(exceptions_reviewed=False),
    lambda value: value["criteria"]["BS1"].update(threshold=True),
    lambda value: value["criteria"]["PM2"].update(metric="UNREVIEWED_METRIC"),
    lambda value: value["criteria"]["PM2"].update(populations=[]),
    lambda value: value["criteria"]["PM2"].update(threshold=.001),
])
def test_unreviewed_or_incomplete_policies_fail_closed(mutate):
    source = profile(); mutate(source)
    with pytest.raises(ValueError): registry.validate(source)


def test_x_linked_subtypes_are_preserved_in_associations():
    assert acmg_context.inheritance_modes({"assertions": [
        {"inheritance": "X-linked dominant"}, {"inheritance": "X-linked recessive"}
    ]}) == ["X_LINKED_DOMINANT", "X_LINKED_RECESSIVE"]


def test_conflicting_manual_population_criteria_require_review():
    for benign in ("BA1", "BS1"):
        result = scoring.combine([dict(code=benign, strength="STAND_ALONE" if benign == "BA1" else "STRONG"),
                                  dict(code="PM2", strength="SUPPORTING")])
        assert result["requires_review"] and result["classification"] == "VUS"


@pytest.fixture
def population_api(selected, monkeypatch):
    run_dir, db, payload = selected
    source, data, calls = profile(), packet(), []
    monkeypatch.setattr(api.acmg_population_rules, "select", lambda identity: copy.deepcopy(source))
    def cached(self, identity, attached=None, fetch=False):
        calls.append(fetch)
        return copy.deepcopy(data)
    monkeypatch.setattr(acmg_evaluation.SourceManager, "population", cached)
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No PVS1 calculation"))
    monkeypatch.setattr(acmg_molecular_impact, "analyze_transcripts", lambda *a, **k: pytest.fail("No sequence analysis"))
    return payload, source, data, calls


def test_api_uses_server_data_not_posted_thresholds_and_can_acquire_explicitly(population_api):
    payload, source, data, calls = population_api
    result = api.evaluate_population({**payload, "profile": {"threshold": 0}, "population": {"af": 0}})
    assert result["criteria"][0]["code"] == "BS1" and calls == [False]
    api.evaluate_population({**payload, "fetch_population": True})
    assert calls == [False, True]


def test_compact_population_panel_keeps_the_same_verified_criterion(population_api):
    payload, _, _, _ = population_api
    complete = api.evaluate_population(payload)
    compact = api.evaluate_population({**payload, "include_evidence": False})
    assert "evidence" not in compact and compact["evidence_summary"]["joint"]["af"] == .002
    assert compact["criteria"] == complete["criteria"] and compact["evidence_id"] == complete["evidence_id"]
    request = {**payload, "criteria": compact["criteria"], "signature": api.load_classification(payload)["signature"], "include_evidence": False}
    saved = api.save_classification(request)["saved"]
    assert "evidence_ref" in saved["assessment"]["population_evidence"]
    assert not api.load_classification({**payload, "include_evidence": False})["needs_review"]


def test_compact_population_response_preserves_coverage_provenance(population_api):
    payload, _, data, _ = population_api
    coverage = dict(available=True, adequate=True, scope="site", method="ALL_COMPONENTS", mean=None,
        components={"exomes": dict(mean=40, coverage_release="4.0"), "genomes": dict(mean=32, coverage_release="3.0.1")})
    data["data"]["datasets"]["joint"]["coverage"] = coverage
    full = api.evaluate_population(payload)
    compact = api.evaluate_population({**payload, "include_evidence": False})
    assert compact["evidence_summary"]["joint"]["coverage"] == coverage
    assert compact["evidence_id"] == full["evidence_id"]


def test_population_save_is_audited_and_invalidates_on_source_changes(population_api):
    payload, source, data, calls = population_api
    result = api.evaluate_population(payload)
    request = {**payload, "criteria": result["criteria"], "signature": api.load_classification(payload)["signature"]}
    record = api.save_classification(request)["saved"]
    evidence = record["assessment"]["population_evidence"]
    assert evidence["evidence_id"] == result["evidence_id"]
    assert evidence["profile"]["version"] == "test-1"
    assert not api.load_classification(payload)["needs_review"]
    # Public retrieval timestamps have no clinical meaning.
    data["data"]["retrieved_at"] = "different cache access"
    assert not api.load_classification(payload)["needs_review"]
    source["version"] = "test-2"
    assert api.load_classification(payload)["needs_review"]
    with pytest.raises(HTTPException):
        api.save_classification({**request, "expected_revision": 1})


def test_population_criterion_cannot_be_forged_or_reused_in_another_context(population_api):
    payload, source, data, calls = population_api
    result = api.evaluate_population(payload)
    request = {**payload, "criteria": result["criteria"], "signature": api.load_classification(payload)["signature"]}
    forged = copy.deepcopy(request)
    forged["criteria"][0]["strength"] = "VERY_STRONG"
    with pytest.raises(HTTPException): api.save_classification(forged)
    data["data"]["datasets"]["joint"]["grpmax_faf95"] = .0005
    with pytest.raises(HTTPException): api.save_classification(request)


def test_existing_graphql_cache_adapter_supplies_joint_even_when_genomes_are_absent(selected, tmp_path, monkeypatch):
    from helper_variants import gnomad_frequency as gnomad
    _, _, payload = selected
    path = tmp_path / "population.sqlite"
    monkeypatch.setenv("HELPER_GNOMAD_FREQUENCY_CACHE", str(path))
    source = profile(); source["gnomad_releases"] = [gnomad.FREQUENCY_RELEASE]
    rules_path = tmp_path / "rules.json"
    rules_path.write_text(json.dumps(dict(schema_version=1, profiles=[source])))
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(rules_path))
    raw = dict(variant_id="1-1100-C-T", joint=dict(ac=2000, an=1000000, filters=[], flags=[],
               populations=[dict(id="nfe", ac=1000, an=500000)],
               faf95=dict(popmax=.0015, popmax_population="nfe")))
    allele = ("GRCh38", "1", 1100, "C", "T")
    parsed = gnomad._parse_response({"data": {"variant": raw}}, gnomad.DATASETS["GRCh38"], allele, "")
    gnomad._store(path, gnomad.cache_key(*allele), parsed)
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Cache-only evaluation must not fetch"))
    result = api.evaluate_population(payload)
    assert result["dataset"] == "joint" and result["release"] == gnomad.FREQUENCY_RELEASE
    assert [row["code"] for row in result["criteria"]] == ["BS1"]
    assert result["evidence"]["genomes"]["presence"] == "NOT_OBSERVED"


def test_mismatched_release_cannot_activate_a_criterion():
    data = packet()
    data["data"]["release"] = "unreviewed"
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert "release" in result["results"][0]["reason"]


def test_compact_api_retains_absence_quality_and_regional_coverage(population_api):
    payload, source, data, calls = population_api
    joint = data["data"]["datasets"]["joint"]
    joint.update(presence="NOT_OBSERVED", ac=None, an=None, af=None, filters=None)
    data["data"].update(retrieval_status="NOT_FOUND", region_coverage={
        "status": "ADEQUATE", "datasets": {"exomes": {"adequate": True, "mean": 30}}})
    full = api.evaluate_population(payload)
    compact = api.evaluate_population({**payload, "include_evidence": False})
    assert "evidence" not in compact
    assert compact["source_summary"] == full["source_summary"]
    assert compact["evidence_summary"]["joint"]["presence"] == "NOT_OBSERVED"
    assert compact["evidence_summary"]["joint"]["filters"] is None
    assert all(row["status"] == "NOT_EVALUABLE" and "non osservata" in row["reason"] for row in compact["results"])
