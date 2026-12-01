"""Pinned real VCEP rules, conservative general fallback, synthetic allele facts."""
import copy
import json

import pytest

from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_import as importer
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_digest import digest
from test_acmg_population import identity, packet, outcomes


@pytest.fixture(autouse=True)
def bundled(monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)


def context(gene, disease, mode="AUTOSOMAL_DOMINANT"):
    return {**identity(mode), "gene": gene, "disease": disease}


def evaluate(selected, data):
    data = copy.deepcopy(data)
    if data["data"]["release"] == "synthetic":
        data["data"]["release"] = "4.1.1"  # Synthetic counts exercise the reviewed release contract.
    return population.evaluate(selected, data, rules.select(selected), policy_coverage=rules.coverage(selected))


def artifact(name):
    return json.loads((rules.RESOURCES / name).read_text())


def test_all_catalogued_rules_keep_sources_identifiers_and_release_status():
    catalog = artifact("acmg_population_vcep_catalog.json")
    assert len(catalog["entries"]) == 130
    assert len({entry["id"] for entry in catalog["entries"]}) == 127
    assert len({c["gene"] for e in catalog["entries"] for c in e["contexts"]}) == 137
    for entry in catalog["entries"]:
        assert all(code["label"] in rules.CODES for code in entry["codes"])
        assert digest({key: value for key, value in entry.items() if key != "population_digest"})["value"] == entry["population_digest"]
        assert entry["source"].startswith("https://cspec.genome.network/")
    assert not next(entry for entry in catalog["entries"] if entry["id"] == "GN024")["released"]


def test_executable_profiles_rebuild_exactly_from_pinned_reviewed_recipes():
    catalog = artifact("acmg_population_vcep_catalog.json")
    recipes = artifact("acmg_population_vcep_recipes.json")
    expected = artifact("acmg_population_vcep_profiles.json")
    assert importer.compile_profiles(catalog, recipes) == expected
    assert len(expected["profiles"]) == 149
    assert all(item["policy_type"] == "VCEP" and item["gnomad_releases"] == (
        ["4.1.0", "4.1.1"] if item["parameters"]["cspec_id"] == "GN002" else
        ["2.1.1"] if item["parameters"]["cspec_id"] == "GN089" else
        ["2.1.1", "3.1", "3.1.2"] if item["parameters"]["cspec_id"] in {"GN092", "GN097"} else ["4.1.1"])
        for item in expected["profiles"])
    changed = copy.deepcopy(catalog)
    changed["entries"][0]["population_digest"] = "changed"
    selected_id = recipes["recipes"][0]["document"]
    next(e for e in changed["entries"] if e["id"] == selected_id)["population_digest"] = "changed"
    with pytest.raises(ValueError, match="nuova revisione"):
        importer.compile_profiles(changed, recipes)
    changed = copy.deepcopy(catalog)
    next(e for e in changed["entries"] if e["id"] == selected_id)["released"] = False
    with pytest.raises(ValueError):
        importer.compile_profiles(changed, recipes)


def test_real_rasopathy_thresholds_and_strict_absence_remain_distinct():
    selected = context("HGNC:9644", "MONDO:0021060")  # PTPN11, RASopathy.
    source = rules.select(selected)
    assert source["version"] == "2.3" and source["parameters"]["cspec_id"] == "GN043"
    result = evaluate(selected, packet(.001, .0005))
    assert [row["code"] for row in result["criteria"]] == ["BA1"]
    result = evaluate(selected, packet(.001, .00025))
    assert [row["code"] for row in result["criteria"]] == ["BS1"]
    result = evaluate(selected, packet(.000002, 0))
    assert outcomes(result)["PM2"]["status"] == "NOT_MET"
    assert outcomes(result)["PM2"]["metric"] == "AC" and outcomes(result)["PM2"]["threshold"] == 0


def test_pten_current_thresholds_keep_the_strong_band_and_ba1_boundary():
    selected = context("HGNC:9588", "MONDO:0017623")
    source = rules.select(selected)
    assert source["version"] == "3.2"
    result = evaluate(selected, packet(.001, .00056))
    assert [row["code"] for row in result["criteria"]] == ["BS1"]
    assert result["criteria"][0]["strength"] == "STRONG"
    assert evaluate(selected, packet(.001, .000561))["criteria"][0]["code"] == "BA1"
    assert outcomes(evaluate(selected, packet(.0001, .0000043)))["BS1"]["status"] == "NOT_MET"
    assert "Conteggi insufficienti" in outcomes(evaluate(selected, packet(.000002, 0)))["PM2"]["reason"]


@pytest.mark.parametrize("gene,disease,threshold", [
    ("HGNC:12687", "MONDO:0008667", .00000156),  # VHL.
    ("HGNC:11621", "MONDO:0015967", .000003),  # HNF1A.
    ("HGNC:5024", "MONDO:0015967", .000003),  # HNF4A.
])
def test_explicit_faf_pm2_uses_its_own_metric_and_inclusive_boundary(gene, disease, threshold):
    selected = context(gene, disease)
    result = evaluate(selected, packet(.00005, threshold))
    assert [row["code"] for row in result["criteria"]] == ["PM2"]
    assert outcomes(result)["PM2"]["metric"] == "FAF95"
    assert outcomes(result)["PM2"]["threshold"] == threshold
    assert not evaluate(selected, packet(.00005, threshold + 1e-10))["criteria"]
    assert not evaluate(selected, packet(0, 0))["criteria"]  # No manufactured absence.
    data = packet(.000002, 0)
    data["data"]["datasets"]["joint"]["grpmax_faf95_population"] = None
    assert not evaluate(selected, data)["criteria"]  # No inferred population/FAF.


def test_runx1_requires_the_specified_population_ac_and_an():
    selected = context("HGNC:10471", "MONDO:0011071")
    data = packet(.002, .0016)
    data["data"]["datasets"]["joint"]["populations"][0].update(ac=4, an=2000, af=.002)
    result = evaluate(selected, data)
    assert not result["criteria"]
    assert "AC insufficiente" in outcomes(result)["BA1"]["reason"]
    data["data"]["datasets"]["joint"]["populations"][0].update(ac=5, an=2000, af=.0025)
    assert evaluate(selected, data)["criteria"][0]["code"] == "BA1"


def test_idua_observed_af_requires_all_configured_continental_populations():
    selected = context("HGNC:5391", "MONDO:0001586", "AUTOSOMAL_RECESSIVE")
    source = rules.select(selected)
    assert source["criteria"]["PM2"]["metric"] == "AF"
    data = packet(.0001, .00005)
    groups = [dict(id=name, ac=10, an=100000, af=.0001) for name in source["criteria"]["PM2"]["populations"]]
    data["data"]["datasets"]["joint"]["populations"] = groups
    assert evaluate(selected, data)["criteria"][0]["code"] == "PM2"
    groups[-1]["ac"], groups[-1]["af"] = 30, .0003
    assert outcomes(evaluate(selected, data))["PM2"]["status"] == "NOT_MET"
    groups.pop()
    assert outcomes(evaluate(selected, data))["PM2"]["status"] == "NOT_EVALUABLE"


def test_catalogued_but_unsupported_contexts_never_receive_general_ba1():
    cases = [context("HGNC:1100", "MONDO:0003582"),  # BRCA1, source-specific requirements.
             context("HGNC:9588", "MONDO:9999999"),  # PTEN, different disease.
             context("HGNC:4195", "MONDO:0015967")]  # GCK semidominant != AD.
    for selected in cases:
        source = rules.select(selected)
        assert source["policy_type"] == "LOCAL_STANDARD" and "BA1" not in source["criteria"]
        assert rules.coverage(selected)["status"] == "LOCAL_STANDARD"
        result = evaluate(selected, packet(.1, .09))
        assert [row["code"] for row in result["criteria"]] == ["BS1"]
        assert result["policy_coverage"]["sources"]


def test_local_standard_retains_general_ba1_and_excludes_it_for_known_exception_genes():
    selected = identity()
    source = rules.select(selected)
    assert source["policy_type"] == "LOCAL_STANDARD" and set(source["criteria"]) == {"BA1", "BS1", "PM2"}
    assert [row["code"] for row in evaluate(selected, packet(.06, .05))["criteria"]] == ["BS1"]
    assert evaluate(selected, packet(.06, .050001))["criteria"][0]["code"] == "BA1"
    assert [row["code"] for row in evaluate(selected, packet(.000002, 0))["criteria"]] == ["PM2"]
    assert source["criteria"]["BS1"]["threshold"] == .01
    assert source["criteria"]["PM2"]["threshold"] == .0001
    assert source["parameters"]["clinical_validation"] is False
    for gene in artifact("acmg_population_general.json")["excluded_genes"]:
        source = rules.select({**selected, "gene": gene})
        assert "BA1" not in source["criteria"] and "BS1" not in source["criteria"]
    assert rules.coverage({**selected, "gene": "HGNC:4886"})["status"] == "GENERAL_BA1_EXCEPTION"
    for changes in [dict(gene="GENE_SYMBOL"), dict(disease=None), dict(inheritance=[]),
                    dict(inheritance=["AUTOSOMAL_DOMINANT", "AUTOSOMAL_RECESSIVE"])]:
        assert rules.select({**selected, **changes}) is None


def test_explicit_local_registry_is_authoritative_and_empty_registry_disables_defaults(tmp_path, monkeypatch):
    path = tmp_path / "registry.json"
    path.write_text('{"schema_version":1,"profiles":[]}')
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(path))
    assert rules.select(identity()) is None
    assert rules.coverage(identity())["status"] == "LOCAL_REGISTRY"


def test_unreviewed_gnomad_release_cannot_apply_bundled_or_general_rules():
    data = packet(.1, .09)
    data["data"]["release"] = "future-release"
    for selected in [identity(), context("HGNC:9644", "MONDO:0021060")]:
        assert not evaluate(selected, data)["criteria"]


def test_invalid_extra_numeric_constraints_are_rejected():
    source = rules.select(context("HGNC:10471", "MONDO:0011071"))
    for change in [dict(minimum_ac=0), dict(minimum_ac=True), dict(maximum_threshold=.0001),
                   dict(maximum_operator=">"), dict(maximum_threshold=float("nan"))]:
        changed = copy.deepcopy(source)
        changed["criteria"]["BS1"].update(change)
        with pytest.raises(ValueError):
            rules.validate(changed)


def test_importer_rejects_mixed_source_revisions_and_unresolved_gene_identity():
    summary = dict(status=dict(code=200), data=[dict(svi=dict(id="GNTEST", label="Source version 1", iri="https://cspec.genome.network/test"),
        ruleSet=dict(id="1"), genes=[dict(label="SYNTH")], geneType="nuclear", codes=[])])
    document = dict(status=dict(code=200), data=dict(entId="GNTEST", entContent=dict(title="Source version 1", version="1",
        states=[dict(name="Released", current=True)]), ld=dict(Gene=[dict(entId="SYNTH", entContent=dict(HGNC=dict(hgnc_id="HGNC:1")))],
        RuleSet=[dict(ldhId="1", entContent=dict(genes=[dict(gene="SYNTH", diseases=[])]))])))
    assert importer.catalog(summary, {"GNTEST": document}, "2026-11-13")["entries"][0]["released"]
    document["data"]["entContent"]["title"] = "Source version 2"
    with pytest.raises(ValueError, match="revisioni diverse"):
        importer.catalog(summary, {"GNTEST": document}, "2026-11-13")
    document["data"]["entContent"]["title"] = "Source version 1"
    document["data"]["ld"]["Gene"] = []
    with pytest.raises(ValueError, match="HGNC"):
        importer.catalog(summary, {"GNTEST": document}, "2026-11-13")
