"""Population wiring: first GRCh37 acquisition and public RAD50 absence replay."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_evidence_store as archive
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_sources import SourceManager
from helper_variants import gnomad_frequency as gnomad
from test_acmg_population import identity, packet, profile


@pytest.fixture(autouse=True)
def isolated_sources(tmp_path, monkeypatch):
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    for key, name in (("HELPER_LIFTOVER_CACHE", "projection"),
                      ("HELPER_GNOMAD_FREQUENCY_CACHE", "frequency"),
                      ("HELPER_ACMG_POPULATION_PREFERENCES_DB", "preferences"),
                      ("HELPER_ACMG_EVIDENCE_DB", "evidence")):
        monkeypatch.setenv(key, str(tmp_path / (name + ".sqlite")))


@pytest.fixture
def public_absence():
    return json.loads((Path(__file__).parent / "fixtures/acmg_population/rad50_not_observed_20261123.json").read_text())


def test_grch37_acquisition_does_not_require_an_existing_projection(public_absence, monkeypatch):
    selected = public_absence["identity"]
    args = tuple(selected[k] for k in ("assembly", "chromosome", "position", "reference", "alternate"))
    with pytest.raises(ValueError, match="projection"):
        gnomad.cache_key(*args)
    calls = []
    def acquire(*args, **kwargs):
        calls.append(args)
        return copy.deepcopy(public_absence["packet"]["data"])
    monkeypatch.setattr(gnomad, "lookup_variant", acquire)
    result = SourceManager().population(selected, fetch=True)
    assert calls == [args]
    assert result["status"] == "AVAILABLE"
    assert result["data"]["position"] == 132608719


def test_offline_without_projection_rejects_attached_target_and_does_not_fetch(public_absence, monkeypatch, tmp_path):
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Offline evaluation cannot acquire data"))
    result = SourceManager().population(public_absence["identity"], attached=public_absence["packet"]["data"])
    assert result["status"] == "NOT_QUERIED" and result["data"] is None
    evaluated = population.evaluate(public_absence["identity"], result, rules.select(public_absence["identity"]))
    assert all("Proiezione" in r["reason"] for r in evaluated["results"])
    assert not list(tmp_path.glob("*.sqlite"))


def test_invalid_allele_never_reaches_acquisition(monkeypatch):
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Invalid allele cannot be fetched"))
    assert SourceManager().population(identity() | dict(reference="N"), fetch=True)["status"] == "UNSUPPORTED"


@pytest.mark.parametrize("disease,mode", [
    ("MONDO:0013118", "AUTOSOMAL_RECESSIVE"),
    ("MONDO:0016248", "AUTOSOMAL_DOMINANT"),
    ("MONDO:0016419", "AUTOSOMAL_DOMINANT"),
])
def test_public_rad50_absence_keeps_missing_an_visible(public_absence, disease, mode):
    selected = public_absence["identity"] | dict(disease=disease, inheritance=[mode])
    result = population.evaluate(selected, public_absence["packet"], rules.select(selected))
    assert not result["criteria"]
    assert all(r["status"] == "NOT_EVALUABLE" and "non osservata" in r["reason"] and "AN" in r["reason"]
               for r in result["results"])
    assert result["source_summary"]["retrieval_status"] == "NOT_FOUND"
    assert result["source_summary"]["allele"]["position"] == 132608719
    assert result["source_summary"]["region_coverage"]["status"] == "ADEQUATE"
    assert result["evidence"]["joint"]["an"] is None
    compact = archive.compact({"population_evidence": result})
    assert "source_summary" not in compact["population_evidence"]
    assert archive.expand(compact) == {"population_evidence": result}


@pytest.mark.parametrize("change,message", [
    ({"filters": ["discrepant_frequencies"]}, "discrepant_frequencies"),
    ({"filters": None}, "Filtri di qualità Joint non disponibili"),
    ({"flags": ["unknown_quality_flag"]}, "unknown_quality_flag"),
    ({"flags": None}, "Qualità dei dati Joint"),
    ({"an": None}, "manca AN"),
    ({"an": 0}, "non validi o discordanti"),
    ({"af": .5}, "non validi o discordanti"),
])
def test_distinct_quality_and_count_failures_remain_blocked(change, message):
    data = packet(.000002, 0)
    data["data"]["datasets"]["joint"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert all(r["status"] == "NOT_EVALUABLE" and message in r["reason"] for r in result["results"])


@pytest.mark.parametrize("status,message", [("NOT_QUERIED", "non presenti in cache"), ("ERROR", "non riuscita"),
                                           ("UNSUPPORTED", "non supportati")])
def test_missing_source_reason_is_not_overwritten_by_a_release_mismatch(status, message):
    result = population.evaluate(identity(), {"status": status, "data": None}, profile())
    assert all(message in r["reason"] and "release" not in r["reason"] for r in result["results"])


def test_cached_ordinary_data_still_enables_pm2_and_bs1_without_network(monkeypatch):
    args = ("GRCh38", "1", 1100, "C", "T")
    source = profile()
    source["gnomad_releases"] = [gnomad.FREQUENCY_RELEASE]
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Existing cache is sufficient"))
    for ac, faf, expected in ((2, 0, "PM2"), (2000, .0015, "BS1"), (100000, .09, "BA1")):
        group = dict(id="nfe", ac=ac, an=1000000)
        variant = dict(variant_id="1-1100-C-T", joint=dict(ac=ac, an=1000000, filters=[], flags=[],
                       populations=[group], faf95=dict(popmax=faf, popmax_population="nfe")))
        raw = gnomad._parse_response({"data": {"variant": variant}}, gnomad.DATASETS["GRCh38"], args, "")
        gnomad._store(gnomad.cache_path(), gnomad.cache_key(*args), raw)
        result = population.evaluate(identity(), SourceManager().population(identity()), source)
        assert [r["code"] for r in result["criteria"]] == [expected]


def test_refreshing_only_acquisition_dates_does_not_invalidate_evidence(public_absence):
    selected = public_absence["identity"]
    source = rules.select(selected)
    before = population.evaluate(selected, public_absence["packet"], source)
    public_absence["packet"]["data"]["retrieved_at"] = "2030-01-01T00:00:00Z"
    public_absence["packet"]["data"]["region_coverage"]["retrieved_at"] = "2030-01-01T00:00:00Z"
    after = population.evaluate(selected, public_absence["packet"], source)
    assert before["evidence_id"] == after["evidence_id"]
