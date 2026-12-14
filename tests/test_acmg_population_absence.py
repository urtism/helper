"""Two PM2 routes: public covered-absence replays and fail-closed boundaries."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_evaluation
from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_absence as absence, acmg_population_preferences as preferences
from helper_next.core import acmg_population_evaluability as evaluability
from helper_next.core import acmg_evidence_store as archive
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_sources import SourceManager
from helper_variants import gnomad_frequency as gnomad, liftover
from test_acmg_population import outcomes, identity, packet


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.delenv("HELPER_ACMG_REFERENCE_CONFIG", raising=False)
    for key, name in (("HELPER_LIFTOVER_CACHE", "projection"), ("HELPER_GNOMAD_FREQUENCY_CACHE", "frequency"),
                      ("HELPER_ACMG_POPULATION_PREFERENCES_DB", "preferences"), ("HELPER_ACMG_EVIDENCE_DB", "evidence")):
        monkeypatch.setenv(key, str(tmp_path / (name + ".sqlite")))
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Cached evaluation cannot fetch"))
    monkeypatch.setattr(liftover, "_request_json", lambda *a, **k: pytest.fail("No new projection request"))


@pytest.fixture
def cases(monkeypatch):
    data = json.loads((Path(__file__).parent / "fixtures/acmg_population/covered_absence_20261123.json").read_text())["cases"]
    projections = {"|".join(map(str, gnomad._identity_allele(c["identity"]))): c["projection"] for c in data}
    monkeypatch.setattr(liftover, "_cached", lambda database, key: projections.get(key))
    return data


def evaluate(case, profile=None):
    selected = case["identity"]
    source = SourceManager().population(selected, attached=case["packet"]["data"])
    return population.evaluate(selected, source, profile or rules.select(selected))


@pytest.mark.parametrize("index,datasets", [(0, {"genomes"}), (1, {"exomes", "genomes"})])
def test_public_cases_activate_only_pm2_without_fabricating_frequency(cases, index, datasets, tmp_path):
    result = evaluate(cases[index])
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["route"] == "COVERED_ABSENCE"
    assert set(pm2["calculation"]["datasets"]) == datasets
    assert pm2["calculation"]["normalization"]["method"] == "NCBI_CONTEXTUAL_VCF"
    assert pm2["calculation"]["denominator_inferred"] is False
    assert pm2["calculation"]["comparison_af"] == 0
    assert all(pm2[key] is None for key in ("value", "ac", "an", "threshold", "minimum_an"))
    assert [r["code"] for r in result["criteria"]] == ["PM2"]
    assert all(row["ac"] is None and row["an"] is None and row["af"] is None for row in result["evidence"].values())
    assert not list(tmp_path.glob("*.sqlite"))
    stored = archive.compact({"population_evidence": result})
    assert archive.expand(stored) == {"population_evidence": result}


@pytest.mark.parametrize("change", [
    {"status": "LOW", "adequate": False}, {"available": False}, {"mean_min": 19.99},
    {"over_20_min": .7999}, {"positions_evaluated": 51}, {"positions_expected": 51},
    {"locus_status": "LOW"}, {"fraction_bases_adequate": .99}, {"mean_min": True},
])
def test_inadequate_genome_cannot_be_rescued_by_low_exomes_or_a_summary_flag(cases, change):
    region = cases[0]["packet"]["data"]["region_coverage"]
    region["datasets"]["genomes"].update(change)
    region["status"] = "ADEQUATE"  # Aggregate flags are not sufficient evidence.
    assert outcomes(evaluate(cases[0]))["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("field,value", [("start", 61438360), ("stop", 61438409), ("locus_stop", 61438384),
                                        ("chromosome", "12"), ("reference_build", "GRCh37"), ("policy_version", "old")])
def test_coverage_must_match_the_whole_allele_and_its_flanks(cases, field, value):
    cases[0]["packet"]["data"]["region_coverage"][field] = value
    assert outcomes(evaluate(cases[0]))["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("dataset,change", [("joint", {"presence": "PRESENT"}), ("exomes", {"ac": 1}),
                                            ("genomes", {"flags": ["lcr"]}), ("genomes", {"unreliable": True}),
                                            ("exomes", {"filters": ["unknown_filter"]})])
def test_any_observation_or_contradictory_quality_prevents_absence(cases, dataset, change):
    cases[0]["packet"]["data"]["datasets"][dataset].update(change)
    assert outcomes(evaluate(cases[0]))["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("field,value", [("partial", True), ("error", "Incomplete GraphQL response"),
                                        ("variant_flags", ["segdup"]), ("release", "4.0"), ("parser_version", "old")])
def test_incomplete_or_unqualified_sources_never_activate_absence(cases, field, value):
    cases[0]["packet"]["data"][field] = value
    assert outcomes(evaluate(cases[0]))["PM2"]["status"] == "NOT_EVALUABLE"


def test_indel_needs_normalization_not_just_supplied_projection(cases):
    cases[0]["projection"]["validation"] = {}
    result = outcomes(evaluate(cases[0]))["PM2"]
    assert result["status"] == "NOT_EVALUABLE" and "normalizzazione" in result["reason"]


def test_a_stale_qualification_cannot_survive_changed_source_facts(cases):
    source = SourceManager().population(cases[0]["identity"], attached=cases[0]["packet"]["data"])
    source["data"]["datasets"]["genomes"]["ac"] = 1
    result = population.evaluate(cases[0]["identity"], source, rules.select(cases[0]["identity"]))
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"


def test_vcep_without_an_uses_local_covered_absence_without_calculating_upper_bound(cases):
    case = cases[0]
    case["identity"].update(gene="HGNC:7577", disease="MONDO:0005045")
    result = evaluate(case)
    assert result["profile"]["policy_type"] == "VCEP"
    assert result["profile"]["criteria"]["PM2"]["metric"] == "AF_UPPER95"
    pm2 = outcomes(result)["PM2"]
    assert pm2["route"] == "COVERED_ABSENCE" and pm2["status"] == "MET"
    assert pm2["value"] is None and pm2["an"] is None
    assert pm2["calculation"]["comparison_af"] == 0
    assert pm2["calculation"]["policy_basis"] == absence.LOCAL_POLICY_BASIS
    assert result["criteria"][0]["source"] == absence.LOCAL_POLICY_SOURCE
    assert any("regola locale HELPER" in warning for warning in pm2["warnings"])


def test_gene_scope_requirement_needs_gene_coverage_even_when_locus_absence_is_verified(cases):
    case = cases[0]
    case["identity"].update(gene="HGNC:1748", disease="MONDO:0007648")
    result = evaluate(case)
    assert result["profile"]["criteria"]["PM2"]["coverage_scope"] == "gene"
    assert result["source_summary"]["covered_absence"]["status"] == "QUALIFIED"
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"


@pytest.mark.parametrize("disease,mode,genome_depth,missing_base,exome_depth,expected_datasets,local", [
    ("MONDO:0700270", "AUTOSOMAL_DOMINANT", 30.976, False, 22, {"genomes"}, False),
    ("MONDO:0008840", "AUTOSOMAL_RECESSIVE", 30.976, False, 22, {"genomes"}, False),
    ("MONDO:0018266", "AUTOSOMAL_RECESSIVE", 30.976, False, 22, {"genomes"}, False),
    ("MONDO:0700270", "AUTOSOMAL_DOMINANT", 30, False, 22, {"exomes", "genomes"}, True),
    ("MONDO:0700270", "AUTOSOMAL_DOMINANT", 30.976, True, 12, {"exomes"}, True),
    ("MONDO:0700270", "AUTOSOMAL_DOMINANT", 30.976, True, 9, set(), False),
])
def test_atm_indel_uses_covered_absence_and_warns_when_local_coverage_is_used(
        disease, mode, genome_depth, missing_base, exome_depth, expected_datasets, local):
    source = "GRCh37", "11", 108153606, "GGTAAGTTTAT", "G"
    target = "GRCh38", "11", 108282879, "GGTAAGTTTAT", "G"
    projection = dict(status="mapped", method="NCBI Variation Services SPDI",
                      validation={"status": "contextual_allele"}, source=dict(zip(absence.RAW_FIELDS, source)),
                      target=dict(zip(absence.RAW_FIELDS, target)))
    liftover._store(liftover.cache_path(), "|".join(map(str, source)), projection)
    raw = gnomad._parse_response({"data": {"variant": None}}, gnomad.DATASETS["GRCh38"], target, None)
    region = gnomad._region_coverage_context(target)
    start, stop = region["locus_start"], region["locus_stop"]
    genome_stop = stop - 1 if missing_base else stop
    gnomad._apply_region_coverage(region, {
        "exome": [{"pos": pos, "mean": exome_depth, "over_20": .60} for pos in range(start, stop + 1)],
        "genome": [{"pos": pos, "mean": genome_depth if pos == stop else 31, "over_20": .97}
                   for pos in range(start, genome_stop + 1)],
    })
    raw["region_coverage"] = region
    gnomad._store(gnomad.cache_path(), gnomad.cache_key(*target), raw)
    selected = dict(zip(absence.FIELDS, source), gene="HGNC:795", disease=disease, inheritance=[mode])
    result = PopulationReader([selected]).evaluate(selected)
    pm2 = outcomes(result)["PM2"]
    checks = evaluability.build(result)["PM2"]["datasets"]
    assert pm2["status"] == ("MET" if expected_datasets else "NOT_EVALUABLE")
    assert pm2["route"] == "COVERED_ABSENCE"
    assert pm2["strength"] == "SUPPORTING"
    assert all(pm2[key] is None for key in ("value", "ac", "an"))
    for name in ("exomes", "genomes"):
        assert checks[name]["status"] == (("WARNING" if local else "PASS") if name in expected_datasets else "BLOCKED")
    if expected_datasets:
        assert pm2["calculation"]["coverage_requirement"] == {"minimum_mean": 30, "operator": ">"}
        assert pm2["calculation"]["comparison_af"] == 0
        assert set(pm2["calculation"]["datasets"]) == expected_datasets
        assert [row["code"] for row in result["criteria"]] == ["PM2"]
        if local:
            assert result["criteria"][0]["source"] == absence.LOCAL_POLICY_SOURCE
            assert any("requisito del profilo > 30×" in warning for warning in pm2["warnings"])
        else:
            assert result["criteria"][0]["source"] == result["profile"]["source"]
    else:
        assert not result["criteria"]
        assert "> 30×" in pm2["reason"] and checks["genomes"]["status"] == "BLOCKED"


def test_numerical_route_and_saved_local_override_keep_their_threshold(cases):
    selected = cases[0]["identity"]
    current = rules.select(selected)
    settings = rules.threshold_settings(selected, current)
    rules.save_thresholds(selected, {"BS1": .001, "PM2": .00001}, expected_revision=0, profile_digest=settings["profile_digest"])
    chosen = rules.select(selected)
    assert chosen["criteria"]["PM2"]["threshold"] == .00001
    assert outcomes(evaluate(cases[0]))["PM2"]["status"] == "MET"
    source = packet(.000002, 0)
    source["data"]["release"] = "4.1.1"
    result = population.evaluate(selected, source, chosen)
    assert outcomes(result)["PM2"]["route"] == "QUANTITATIVE"
    # Measured total counts take the numerical route without inferring absence.
    assert outcomes(result)["PM2"]["status"] == "MET"
    assert outcomes(result)["PM2"]["value"] == .000002


def test_old_standard_overrides_upgrade_in_memory_without_rewriting_history(cases):
    selected = cases[0]["identity"]
    old = rules.standard(selected)
    old["criteria"]["PM2"].pop("covered_absence_policy")
    old["criteria"]["PM2"]["threshold"] = .00001
    old.update(policy_type="LOCAL_OVERRIDE", parameters={"local_override": {"base_source": old["source"]}})
    preferences.save(selected, old, 0)
    before = preferences.path().read_bytes()
    current = rules.select(selected)
    assert current["criteria"]["PM2"]["covered_absence_policy"] == absence.VERSION
    assert current["criteria"]["PM2"]["threshold"] == .00001
    assert preferences.path().read_bytes() == before
    assert "covered_absence_policy" not in preferences.latest(selected)["profile"]["criteria"]["PM2"]


def test_unchanged_public_facts_ignore_retrieval_dates(cases):
    before = evaluate(cases[0])
    cases[0]["packet"]["data"]["region_coverage"]["retrieved_at"] = "2030-01-01T00:00:00Z"
    cases[0]["projection"]["retrieved_at"] = "2030-01-01T00:00:00Z"
    assert evaluate(cases[0])["evidence_id"] == before["evidence_id"]


def test_route_is_not_enabled_by_missing_data_or_for_other_criteria():
    selected = identity()
    assert not population.evaluate(selected, {"status": "NOT_QUERIED"}, rules.select(selected))["criteria"]
    profile = rules.select(selected)
    profile["criteria"]["BS1"]["covered_absence_policy"] = absence.VERSION
    with pytest.raises(ValueError, match="Percorso"):
        rules.validate(profile)


def test_api_compact_save_and_stale_evidence_recheck(cases, tmp_path, monkeypatch):
    from fastapi import HTTPException
    from helper_next.api import acmg_calculator as api
    selected = cases[0]["identity"] | dict(sample="synthetic", transcript="SYNTHETIC.1")
    monkeypatch.setattr(api, "_classification_selection", lambda payload: (tmp_path, selected, "fixture-signature", False))
    monkeypatch.setattr(gnomad, "cached_variant", lambda *a, **k: cases[0]["packet"]["data"])
    monkeypatch.setattr(acmg_evaluation, "calculate_pvs1", lambda *a, **k: pytest.fail("No molecular recomputation"))
    full = api.evaluate_population({})
    compact = api.evaluate_population({"include_evidence": False})
    assert compact["dataset"] == "genomes" and "evidence" not in compact
    assert compact["source_summary"] == full["source_summary"]
    assert compact["evidence_summary"]["genomes"]["an"] is None
    request = dict(signature="fixture-signature", criteria=compact["criteria"])
    saved = api.save_classification(request)["saved"]
    assert saved["assessment"]["population_evidence"]["results"] == full["results"]
    assert not acmg_evaluation.population_needs_review(saved, selected)
    cases[0]["packet"]["data"]["region_coverage"]["datasets"]["genomes"]["over_20_min"] = .5
    assert acmg_evaluation.population_needs_review(saved, selected)
    with pytest.raises(HTTPException) as exc:
        api.save_classification(request)
    assert exc.value.status_code == 400 and "rivaluta" in exc.value.detail


def test_automatic_overlay_shows_the_qualitative_route_without_molecular_work(cases, monkeypatch):
    from helper_next.core.acmg_population_automatic import PopulationReader
    from helper_next.core.acmg_classification import combine
    monkeypatch.setattr(gnomad, "cached_variant", lambda *a, **k: cases[0]["packet"]["data"])
    molecular = dict(identity=cases[0]["identity"], assessment=combine([]))
    result = PopulationReader().apply(molecular)
    assert result["assessment"]["criteria"][0]["code"] == "PM2"
    assert result["assessment"]["total_points"] == 1
    assert outcomes(result["population"])["PM2"]["route"] == "COVERED_ABSENCE"
    assert molecular["assessment"]["criteria"] == []


def synthetic_case(case, reference, alternate):
    """Small declared GRCh38 locus, with a complete synthetic coverage window."""
    case["identity"].update(assembly="GRCh38", position=100, reference=reference, alternate=alternate)
    raw = case["packet"]["data"]
    raw.update(reference_build="GRCh38", position=100, reference=reference, alternate=alternate)
    region = gnomad._region_coverage_context(gnomad._identity_allele(case["identity"]))
    size = region["stop"] - region["start"] + 1
    region["datasets"] = dict(genomes=dict(status="ADEQUATE", available=True, adequate=True, locus_status="ADEQUATE",
        fraction_bases_adequate=1.0, positions_evaluated=size, positions_expected=size, mean=30, mean_min=30,
        over_20_min=.9, source="Synthetic test coverage"))
    raw["region_coverage"] = region
    return case


def test_snv_absence_does_not_need_indel_alignment(cases):
    result = evaluate(synthetic_case(cases[0], "A", "C"))
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET"
    assert pm2["calculation"]["normalization"]["method"] == "SNV_NO_ALIGNMENT_REQUIRED"


@pytest.mark.parametrize("depth,expected", [(28, "MET"), (20, "MET"), (19.99, "MET"), (10, "MET"), (9.99, "NOT_EVALUABLE")])
def test_snv_uses_locus_measurements_even_when_flanks_fail(cases, depth, expected):
    from helper_next.core.acmg_population_evaluability import build as checks
    case = synthetic_case(cases[0], "A", "C")
    region = case["packet"]["data"]["region_coverage"]
    gnomad._apply_region_coverage(region, {"genome": [
        {"pos": p, "mean": depth if p == 100 else 8, "over_20": .94 if p == 100 else .3}
        for p in range(region["start"], region["stop"] + 1)]})
    assert region["datasets"]["genomes"]["status"] == "LOW"
    result = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == expected
    decision = checks(result)["PM2"]
    if expected == "MET":
        measured = pm2["calculation"]["datasets"]["genomes"]
        assert (measured["start"], measured["stop"], measured["positions_evaluated"]) == (100, 100, 1)
        assert decision["status"] == "EVALUABLE"
        assert decision["datasets"]["genomes"]["status"] == ("WARNING" if depth < 20 else "PASS")
        assert any("copertura non ottimale" in warning for warning in pm2["warnings"]) == (depth < 20)
        assert any("Esomi" in warning for warning in pm2["warnings"])
    else:
        assert decision["blocked_at"] == "evidence"
        assert "copertura" in decision["steps"][-1]["text"]


def test_absent_snv_with_both_cohorts_below_80_percent_uses_locus_with_a_warning(cases):
    from helper_next.core.acmg_population_chart import build
    case = synthetic_case(cases[0], "A", "C")
    region = case["packet"]["data"]["region_coverage"]
    gnomad._apply_region_coverage(region, {name: [{"pos": 100, "mean": 30, "over_20": fraction}]
                                          for name, fraction in (("exome", .79), ("genome", .78))})
    result = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["dataset"] == "joint"
    assert pm2["calculation"]["coverage_fraction_advisory_datasets"] == ["exomes", "genomes"]
    assert any("Esomi" in warning and "79%" in warning for warning in pm2["warnings"])
    assert any("Genomi" in warning and "78%" in warning for warning in pm2["warnings"])
    plotted = {source["id"]: source["quality"]["PM2"]["status"] for source in build(result)["datasets"]}
    assert plotted == {"exomes": "WARNING", "genomes": "WARNING", "joint": "PASS"}


@pytest.mark.parametrize("gene,disease", [
    ("HGNC:7127", "MONDO:0012249"), ("HGNC:7325", "MONDO:0007356"),
    ("HGNC:7329", "MONDO:0005835"), ("HGNC:9122", "MONDO:0013699"),
])
def test_published_lynch_absence_branch_uses_qualified_gnomad_v4(cases, gene, disease):
    case = cases[0]
    case["identity"].update(gene=gene, disease=disease, inheritance=["AUTOSOMAL_DOMINANT"])
    result = evaluate(case)
    pm2 = outcomes(result)["PM2"]
    assert result["profile"]["policy_type"] == "VCEP"
    assert pm2["status"] == "MET" and pm2["route"] == "COVERED_ABSENCE"
    assert pm2["dataset"] == "genomes" and pm2["value"] is None


@pytest.mark.parametrize("reference,alternate,expected", [("A", "AC", "MET"), ("G", "GT", "NOT_EVALUABLE"),
                                                          ("A", "AA", "NOT_EVALUABLE")])
def test_indel_reference_verification_and_left_alignment(cases, tmp_path, monkeypatch, reference, alternate, expected):
    fasta = tmp_path / "reference.fa"
    fasta.write_text(">chr11\n" + "A" * 200 + "\n")
    Path(str(fasta) + ".fai").write_text("chr11\t200\t7\t200\t201\n")
    config = tmp_path / "reference.json"
    config.write_text(json.dumps({"GRCh38": {"fasta": str(fasta), "version": "synthetic-test"}}))
    monkeypatch.setenv("HELPER_ACMG_REFERENCE_CONFIG", str(config))
    result = outcomes(evaluate(synthetic_case(cases[0], reference, alternate)))["PM2"]
    assert result["status"] == expected
    if expected == "MET":
        assert result["calculation"]["normalization"]["method"] == "REFERENCE_NORMALIZED"


def test_explicit_acquisition_can_complete_an_existing_negative_cache_entry(cases, monkeypatch):
    case = cases[0]
    incomplete = copy.deepcopy(case["packet"]["data"])
    incomplete.pop("region_coverage")
    monkeypatch.setattr(gnomad, "cached_variant", lambda *a, **k: incomplete)
    before = SourceManager().population(case["identity"])
    assert before["data"]["covered_absence"]["status"] == "NOT_QUALIFIED"
    calls = []
    def acquire(*args, **kwargs):
        calls.append(kwargs)
        return copy.deepcopy(case["packet"]["data"])
    monkeypatch.setattr(gnomad, "lookup_variant", acquire)
    after = SourceManager().population(case["identity"], fetch=True)
    assert calls == [dict(database=None, include_non_ukb=False)]
    assert after["data"]["covered_absence"]["status"] == "QUALIFIED"
    assert outcomes(population.evaluate(case["identity"], after, rules.select(case["identity"])))["PM2"]["status"] == "MET"
