"""Local PM2 component inference for normalized MNVs."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_evaluation
from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_chart as chart, acmg_evidence_store as archive
from helper_next.core.acmg_sources import SourceManager
from helper_variants import gnomad_frequency as gnomad, liftover
from test_acmg_population import outcomes
from test_acmg_population_absence import isolated, synthetic_case


@pytest.fixture
def case(monkeypatch):
    value = json.loads((Path(__file__).parent / "fixtures/acmg_population/mnv_absence_20261126.json").read_text())
    key = "|".join(map(str, gnomad._identity_allele(value["identity"])))
    monkeypatch.setattr(liftover, "_cached", lambda db, requested: value["projection"] if requested == key else None)
    value["batches"] = []
    def cached(alleles, database=None):
        value["batches"].append((list(alleles), database))
        by_allele = {tuple(row.get(k) for k in ("reference_build", "chromosome", "position", "reference", "alternate")): row
                     for row in value["components"] if row is not None}
        return [by_allele.get(tuple(a)) for a in alleles]
    monkeypatch.setattr(gnomad, "cached_variants", cached)
    monkeypatch.setattr(gnomad, "lookup_variants", lambda *a, **k: pytest.fail("Offline MNV evaluation cannot fetch"))
    return value


def evaluate(case):
    source = SourceManager().population(case["identity"], attached=case["packet"]["data"])
    return population.evaluate(case["identity"], source, rules.select(case["identity"])), source


def test_public_pkd2_mnv_activates_pm2_with_both_components_and_exome_warning(case):
    before = copy.deepcopy(case)
    result, source = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["strength"] == "SUPPORTING" and pm2["dataset"] == "joint"
    assert pm2["route"] == "COVERED_ABSENCE" and [r["code"] for r in result["criteria"]] == ["PM2"]
    assert all(pm2[k] is None for k in ("value", "ac", "an", "threshold"))
    calculation = pm2["calculation"]
    assert calculation["denominator_inferred"] is False
    assert calculation["normalization"]["method"] == "NCBI_CONTEXTUAL_VCF"
    assert [(c["allele"]["position"], c["status"]) for c in calculation["mnv_components"]] == [
        (88057979, "ABSENT"), (88057981, "ABSENT")]
    assert case["batches"] == [([("GRCh38", "4", 88057979, "A", "C"), ("GRCh38", "4", 88057981, "A", "C")], None)]
    assert "2 sostituzioni componenti" in pm2["reason"]
    assert any("assenza inferita" in w for w in pm2["warnings"])
    assert any("Esomi" in w and "riferimento 80%" in w and "non bloccante" in w for w in pm2["warnings"])
    assert case["packet"] == before["packet"] and case["components"] == before["components"]
    plotted = {d["id"]: d for d in chart.build(result)["datasets"]}
    assert all(q["status"] == "PASS" for q in plotted["genomes"]["quality"].values())
    assert plotted["exomes"]["quality"]["PM2"]["status"] == "WARNING"
    assert archive.expand(archive.compact({"population_evidence": result})) == {"population_evidence": result}
    assert source["data"]["mnv_components"] == result["source_summary"]["covered_absence"]["mnv_components"]


@pytest.mark.parametrize("index", [0, 1])
def test_one_verified_absence_is_enough_when_other_component_is_not_cached(case, index):
    case["components"][index] = None
    result, _ = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET"
    assert pm2["calculation"]["mnv_components"][index]["status"] == "NOT_VERIFIED"
    assert any("assenza inferita da chr4:" + str((88057981, 88057979)[index]) in w for w in pm2["warnings"])


@pytest.mark.parametrize("index", [0, 1])
def test_one_verified_absence_is_enough_when_other_component_is_observed(case, index):
    case["components"][index].update(retrieval_status="FOUND", af=.5, ac=100, an=200)
    result, _ = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["route"] == "COVERED_ABSENCE"
    assert pm2["calculation"]["mnv_components"][index]["status"] == "OBSERVED"
    assert pm2["value"] is None and pm2["ac"] is None and pm2["an"] is None
    assert [row["code"] for row in result["criteria"]] == ["PM2"]


@pytest.mark.parametrize("change", [
    {"release": "4.0"}, {"parser_version": "old"}, {"partial": True}, {"error": "incomplete"},
    {"availability": "UNAVAILABLE"}, {"variant_flags": ["segdup"]}, {"flags": ["unknown"]},
    {"filters": ["unknown"]}, {"status": "unknown"}, {"an": 1000}, {"datasets": []},
])
def test_unverified_component_does_not_qualify_absence(case, change):
    case["components"][1] = None
    case["components"][0].update(change)
    result, _ = evaluate(case)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("change", [{"presence": "PRESENT"}, {"ac": 1}, {"populations": [{"id": "nfe"}]},
                                  {"unreliable": True}, {"flags": ["lcr"]}, {"filters": ["unknown"]}])
def test_component_dataset_contradictions_block(case, change):
    case["components"][1] = None
    case["components"][0]["datasets"]["genomes"].update(change)
    result, _ = evaluate(case)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "genomes" in outcomes(result)["PM2"]["reason"]


def test_known_component_filters_warn_only_on_affected_dataset(case):
    case["components"][0]["datasets"]["genomes"]["filters"] = ["AS_VQSR"]
    result, _ = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and any("AS_VQSR" in w for w in pm2["warnings"])
    assert any("AS_VQSR" in w for w in result["warnings"])
    plotted = {d["id"]: d for d in chart.build(result)["datasets"]}
    assert plotted["genomes"]["quality"]["PM2"]["status"] == "WARNING"
    assert "AS_VQSR" in plotted["genomes"]["quality"]["PM2"]["reason"]


def test_mnv_still_requires_valid_normalization_and_coverage(case):
    case["projection"]["validation"]["reference_match"] = False
    result, _ = evaluate(case)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "normalizzazione" in outcomes(result)["PM2"]["reason"]
    assert not case["batches"]
    case["projection"]["validation"]["reference_match"] = None
    for row in case["packet"]["data"]["region_coverage"]["datasets"].values():
        row["positions_evaluated"] = 52
    result, _ = evaluate(case)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "copertura" in outcomes(result)["PM2"]["reason"]


def test_updated_component_facts_invalidate_qualified_and_saved_evidence(case):
    before, source = evaluate(case)
    source["data"]["mnv_components"][0]["source"]["ac"] = 1
    stale = population.evaluate(case["identity"], source, rules.select(case["identity"]))
    assert outcomes(stale)["PM2"]["status"] == "NOT_EVALUABLE"
    case["components"][0].update(retrieval_status="FOUND")
    after, _ = evaluate(case)
    assert before["evidence_id"] != after["evidence_id"]
    assert outcomes(after)["PM2"]["status"] == "MET"
    case["components"][1] = None
    # Previously attached component conclusions are discarded on a fresh read.
    refreshed = SourceManager().population(case["identity"], attached=source["data"])
    assert refreshed["data"]["covered_absence"]["status"] == "NOT_QUALIFIED"


def test_component_acquisition_dates_do_not_invalidate_evidence(case):
    before, _ = evaluate(case)
    for component in case["components"]:
        component["retrieved_at"] = "2030-01-01T00:00:00Z"
    after, _ = evaluate(case)
    assert before["evidence_id"] == after["evidence_id"]


def test_explicit_acquisition_uses_a_single_component_batch_and_selected_database(case, monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: case["packet"]["data"])
    def acquire(alleles, **kwargs):
        calls.append((list(alleles), kwargs))
        return case["components"]
    monkeypatch.setattr(gnomad, "lookup_variants", acquire)
    database = tmp_path / "selected.sqlite"
    source = SourceManager(population_database=database).population(case["identity"], fetch=True)
    assert source["data"]["covered_absence"]["status"] == "QUALIFIED"
    assert len(calls) == 1 and len(calls[0][0]) == 2
    assert calls[0][1] == dict(database=database, include_non_ukb=False)
    assert not case["batches"]


def test_vcep_uses_local_covered_absence_when_all_mnv_components_are_absent(case):
    case["identity"].update(gene="HGNC:7577", disease="MONDO:0005045")
    result, _ = evaluate(case)
    assert result["profile"]["policy_type"] == "VCEP"
    pm2 = outcomes(result)["PM2"]
    assert pm2["route"] == "COVERED_ABSENCE" and pm2["status"] == "MET"
    assert pm2["calculation"]["comparison_af"] == 0
    assert pm2["calculation"]["policy_basis"] == "LOCAL_COVERED_ABSENCE"


def test_grch38_mnv_can_use_a_verified_local_reference(case, tmp_path, monkeypatch):
    synthetic_case(case, "AA", "CC")
    for offset, component in enumerate(case["components"]):
        component["position"] = 100 + offset
    fasta = tmp_path / "reference.fa"
    fasta.write_text(">chr4\n" + "A" * 200 + "\n")
    Path(str(fasta) + ".fai").write_text("chr4\t200\t6\t200\t201\n")
    config = tmp_path / "reference.json"
    config.write_text(json.dumps({"GRCh38": {"fasta": str(fasta), "version": "synthetic-test"}}))
    monkeypatch.setenv("HELPER_ACMG_REFERENCE_CONFIG", str(config))
    result, _ = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["calculation"]["normalization"]["method"] == "REFERENCE_NORMALIZED"
    assert len(pm2["calculation"]["mnv_components"]) == 2


def test_unequal_length_complex_delins_are_still_outside_the_route(case):
    synthetic_case(case, "ATA", "CT")
    result, _ = evaluate(case)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "normalizzazione" in outcomes(result)["PM2"]["reason"] and not case["batches"]


def test_api_rechecks_components_before_accepting_a_saved_pm2(case, tmp_path, monkeypatch):
    from fastapi import HTTPException
    from helper_next.api import acmg_calculator as api
    selected = case["identity"] | dict(sample="synthetic", transcript="SYNTHETIC.1")
    monkeypatch.setattr(api, "_classification_selection", lambda payload: (tmp_path, selected, "fixture-signature", False))
    monkeypatch.setattr(gnomad, "cached_variant", lambda *a, **k: case["packet"]["data"])
    result = api.evaluate_population({"include_evidence": False})
    assert outcomes(result)["PM2"]["status"] == "MET"
    request = dict(signature="fixture-signature", criteria=result["criteria"])
    saved = api.save_classification(request)["saved"]
    pm2 = outcomes(saved["assessment"]["population_evidence"])["PM2"]
    assert len(pm2["calculation"]["mnv_components"]) == 2
    case["components"][1]["retrieval_status"] = "FOUND"
    assert acmg_evaluation.population_needs_review(saved, selected)
    with pytest.raises(HTTPException) as exc:
        api.save_classification(request)
    assert exc.value.status_code == 400 and "rivaluta" in exc.value.detail


@pytest.fixture
def observed_triplet(case, monkeypatch):
    from helper_next.core import acmg_population_absence
    synthetic_case(case, "AAA", "CCC")
    monkeypatch.setattr(acmg_population_absence, "_normalization", lambda *a: {"method": "REFERENCE_NORMALIZED"})
    case["components"].append(copy.deepcopy(case["components"][0]))
    for offset, item in enumerate(case["components"]):
        item.update(position=100 + offset, retrieval_status="FOUND", status="observed")
        item["datasets"]["genomes"] = dict(presence="PRESENT", ac=6 + offset, an=100000,
                                           af=(6 + offset) / 100000, flags=[], filters=[], populations=[])
    return case


def test_three_similar_component_afs_activate_pm2_with_the_lowest_af(observed_triplet):
    from helper_next.core.acmg_population_evaluability import build

    result, _ = evaluate(observed_triplet)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["route"] == "MNV_COMPONENT_AF" and pm2["value"] == .00006
    assert pm2["ac"] is None and pm2["an"] is None
    assert pm2["calculation"]["selected_component"]["allele"]["position"] == 100
    assert any("stima indiretta" in warning for warning in pm2["warnings"])
    assert [row["code"] for row in result["criteria"]] == ["PM2"]
    assert result["requires_review"] is False
    assert build(result)["PM2"]["datasets"]["genomes"]["status"] == "WARNING"


def test_component_20x_fraction_is_still_a_warning_for_observed_alleles(observed_triplet):
    row = observed_triplet["components"][0]["datasets"]["genomes"]
    row["coverage"] = dict(available=True, adequate=False, mean=30, minimum_mean=20,
                           over_20=.6, minimum_over_20=.8)
    result, _ = evaluate(observed_triplet)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET"
    assert any("60% dei campioni a ≥20×" in warning for warning in pm2["warnings"])


@pytest.mark.parametrize("change", ["dissimilar", "above_threshold", "no_common_dataset", "bad_quality"])
def test_proxy_does_not_activate_pm2_with_inadequate_component_frequencies(observed_triplet, change):
    components = observed_triplet["components"]
    if change == "dissimilar":
        components[2]["datasets"]["genomes"].update(ac=13, af=.00013)
    elif change == "above_threshold":
        for i, component in enumerate(components):
            component["datasets"]["genomes"].update(ac=11 + i, af=(11 + i) / 100000)
    elif change == "no_common_dataset":
        components[2]["datasets"]["exomes"] = components[2]["datasets"].pop("genomes")
    else:
        components[2]["variant_flags"] = ["segdup"]
    result, _ = evaluate(observed_triplet)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert not result["criteria"] and result["requires_review"] is False


def test_proxy_uses_highest_of_the_dataset_minima(observed_triplet):
    for i, component in enumerate(observed_triplet["components"]):
        genomes = component["datasets"]["genomes"]
        component["datasets"]["exomes"] = dict(genomes, ac=9 + i, af=(9 + i) / 100000)
    result, _ = evaluate(observed_triplet)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["dataset"] == "exomes" and pm2["value"] == .00009


def test_single_verified_absence_activates_pm2_in_triplet(observed_triplet):
    absent = copy.deepcopy(observed_triplet["packet"]["data"])
    absent.update(position=101, reference="A", alternate="C")
    observed_triplet["components"][1] = absent
    result, _ = evaluate(observed_triplet)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["route"] == "COVERED_ABSENCE"
    assert any("assenza inferita da chr4:101 A>C" in warning for warning in pm2["warnings"])


def test_direct_mnv_observation_takes_precedence_over_the_component_proxy(observed_triplet):
    exact = observed_triplet["packet"]["data"]
    exact.update(retrieval_status="FOUND", status="observed")
    exact["datasets"]["genomes"] = dict(presence="PRESENT", ac=30, an=100000, af=.0003,
                                       flags=[], filters=[], populations=[])
    result, _ = evaluate(observed_triplet)
    pm2 = outcomes(result)["PM2"]
    assert pm2["route"] == "QUANTITATIVE" and pm2["status"] == "NOT_MET" and pm2["value"] == .0003
    assert not observed_triplet["batches"]


def test_report_contains_mnv_components_and_actual_supporting_coverage(case):
    from helper_next.core import acmg_population_report as report
    result, source = evaluate(case)
    variant = dict(reference_build="hg19", chromosome="chr4", position=88979131, reference="ATA", alternate="CTC")
    context = dict(gene="HGNC:9009", gene_label="PKD2", disease="MONDO:0004691", disease_label="ADPKD",
                   inheritance=["AUTOSOMAL_DOMINANT"], transcripts={"NM_000297.4"}, status="SCENARIO_DISPONIBILE", note="Public fixture")
    rows = report.criterion_rows(variant, context, result, source)
    pm2 = next(r for r in rows if r["criterio"] == "PM2")
    assert pm2["esito"] == "MET" and pm2["coverage_utilizzato"] == "exomes | genomes"
    assert pm2["coverage_regionale_sufficiente"] == "SI"
    assert pm2["coverage_exome_esito"] == "ADEQUATE_WITH_WARNING"
    assert "riferimento 80%" in pm2["motivo"]
    assert pm2["tipo_regola"] == "Standard locale" and pm2["af_popolazione"] is None and pm2["an"] is None
    calculation = json.loads(pm2["calcolo"])
    assert len(calculation["mnv_components"]) == 2
    assert all(c["status"] == "ABSENT" for c in calculation["mnv_components"])
