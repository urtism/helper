"""Cached source coverage enables site gates, without inventing Joint depth/AN."""
import copy
import json
import socket

import pytest

from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_coverage as coverage
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_sources import SourceManager
from helper_variants import gnomad_frequency as gnomad
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet


PROFILES = json.loads((rules.RESOURCES / "acmg_population_vcep_profiles.json").read_text())["profiles"]


@pytest.fixture(autouse=True)
def offline(monkeypatch, tmp_path):
    monkeypatch.setattr(socket.socket, "connect", lambda *a: pytest.fail("Unexpected network"))
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)


def profile(namespace="GN024"):
    return next(p for p in PROFILES if p.get("parameters", {}).get("cspec_id") == namespace)


def cached(*, means=(40, 32), over_20=(.95, .9), allele=None, ac=1):
    allele = allele or identity()
    joint = packet(ac, 1000000)["data"]["datasets"]["joint"]
    def product():
        return dict(ac=joint["ac"], an=joint["an"], filters=[], homozygote_count=0, hemizygote_count=0,
                    populations=[dict(id=p["id"], ac=p["ac"], an=p["an"]) for p in joint["populations"]],
                    faf95=dict(popmax=0, popmax_population="nfe"))
    fields = dict(variant_id=f'{allele["chromosome"]}-{allele["position"]}-{allele["reference"]}-{allele["alternate"]}',
                  exome=product(), genome=product(), joint=product(),
                  coverage={name: dict(mean=mean, over_20=fraction) for name, mean, fraction in
                            zip(("exome", "genome"), means, over_20)})
    args = tuple(allele[k] for k in ("assembly", "chromosome", "position", "reference", "alternate"))
    return gnomad._parse_response({"data": {"variant": fields}}, gnomad.DATASETS["GRCh38"], args, "")


def evaluate(raw, namespace="GN024"):
    chosen = profile(namespace)
    selected = {**identity(), "gene": chosen["gene"], "disease": chosen["disease"],
                "inheritance": [chosen["inheritance"]], "reference": raw["reference"], "alternate": raw["alternate"]}
    source = SourceManager().population(selected, attached=raw)
    assert source["status"] == "AVAILABLE"
    return population.evaluate(selected, source, chosen)


def test_cached_site_coverage_reaches_dicer1_pm2_and_immutable_audit():
    raw = cached()
    before = copy.deepcopy(raw)
    result = evaluate(raw)
    assert outcomes(result)["PM2"]["status"] == "MET"
    evidence = result["evidence"]["joint"]
    assert evidence["ac"] == before["datasets"]["joint"]["ac"]  # Never add products.
    fact = evidence["coverage"]
    assert fact["method"] == "ALL_COMPONENTS" and fact["mean"] is None
    assert fact["scope"] == "site"
    assert fact["components"]["exomes"]["mean"] == 40
    assert fact["components"]["genomes"]["coverage_release"] == "3.0.1"
    assert fact["components"]["genomes"]["frequency_release"] == "4.1.1"
    assert fact["components"]["exomes"]["position"] == raw["position"]
    assert raw == before
    changed = evaluate(cached(means=(41, 32)))
    assert changed["evidence_id"] != result["evidence_id"]


def test_qualifying_coverage_keeps_the_cached_payload_unchanged_and_is_idempotent():
    raw = cached()
    before = copy.deepcopy(raw)
    qualified = coverage.qualify(raw)
    assert raw == before
    assert coverage.qualify(qualified) == qualified


def test_multiple_gene_contexts_reuse_one_cached_allele_read_without_fetch(monkeypatch):
    calls = []
    raw = cached()
    def read(*args, **kwargs):
        calls.append(args)
        return copy.deepcopy(raw)
    monkeypatch.setattr(gnomad, "cached_variant", read)
    monkeypatch.setattr(gnomad, "lookup_variant", lambda *a, **k: pytest.fail("Unexpected frequency fetch"))
    reader = PopulationReader()
    for namespace in ("GN024", "GN077", "GN170"):
        chosen = profile(namespace)
        selected = {**identity(), "gene": chosen["gene"], "disease": chosen["disease"], "inheritance": [chosen["inheritance"]]}
        assert outcomes(reader.evaluate(selected))["PM2"]["status"] == "MET"
    assert len(calls) == 1


@pytest.mark.parametrize("namespace,means,expected", [
    ("GN024", (20, 20), "MET"), ("GN024", (40, 19.99), "MET"),
    ("GN077", (40, 30), "NOT_EVALUABLE"), ("GN077", (30.01, 30.01), "MET"),
    ("GN020", (30, 40), "NOT_EVALUABLE"), ("GN020", (31, 31), "MET"),
    ("GN170", (20, 20), "MET"), ("GN173", (20, 20), "MET"),
])
def test_selected_coverage_must_satisfy_the_sources_inclusive_or_strict_depth(namespace, means, expected):
    result = evaluate(cached(means=means), namespace)
    assert outcomes(result)["PM2"]["status"] == expected
    if means == (40, 19.99):
        assert outcomes(result)["PM2"]["dataset"] == "exomes"
        assert any("COPERTURA gnomAD:" in w and "GENOMES" in w for w in result["warnings"])


@pytest.mark.parametrize("means,over", [((40, None), (.95, None)), ((None, 40), (None, .95)),
    ((float("nan"), 40), (.95, .95)), ((True, 40), (.95, .95)),
    ((40, 40), (1.01, .95)), ((40, 40), (.95, float("inf")))])
def test_missing_or_invalid_component_keeps_pm2_non_evaluable(means, over):
    assert outcomes(evaluate(cached(means=means, over_20=over)))["PM2"]["status"] == "NOT_EVALUABLE"


def test_insufficient_twenty_x_fraction_uses_other_cohort_and_warning():
    result = evaluate(cached(means=(40, 40), over_20=(.95, .79)))
    assert outcomes(result)["PM2"]["status"] == "MET"
    assert outcomes(result)["PM2"]["dataset"] == "exomes"
    assert any("COPERTURA gnomAD:" in w and "GENOMES" in w for w in result["warnings"])


@pytest.mark.parametrize("namespace", ["GN007", "GN008"])
def test_site_coverage_never_becomes_gene_coverage(namespace):
    result = evaluate(cached(means=(100, 100)), namespace)
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "gene" in outcomes(result)["PM2"]["reason"]


@pytest.mark.parametrize("edit", [lambda d: d["datasets"].pop("genomes"),
    lambda d: d["datasets"]["exomes"].update(presence="NOT_OBSERVED", ac=None, an=None, af=None, coverage={})])
def test_null_or_missing_product_is_not_assumed_to_contribute_no_denominator(edit):
    raw = cached()
    edit(raw)
    assert outcomes(evaluate(raw))["PM2"]["status"] == "NOT_EVALUABLE"


def test_indel_anchor_coverage_is_not_full_allele_coverage():
    raw = cached(allele={**identity(), "reference": "CT", "alternate": "C"})
    assert coverage.qualify(raw) is raw
    assert outcomes(evaluate(raw))["PM2"]["status"] == "NOT_EVALUABLE"


def test_count_zero_still_needs_independent_callability_evidence():
    result = evaluate(cached(ac=0), "GN157")
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert not result["evidence"]["joint"].get("absence_evaluable")


def test_unobserved_allele_is_not_synthesized_from_regional_coverage():
    args = tuple(identity()[k] for k in ("assembly", "chromosome", "position", "reference", "alternate"))
    raw = gnomad._parse_response({"data": {"variant": None}}, gnomad.DATASETS["GRCh38"], args, "")
    raw["region_coverage"] = {"status": "ADEQUATE", "datasets": {"exomes": {"mean": 100}, "genomes": {"mean": 100}}}
    result = evaluate(raw)
    assert not result["criteria"]
    assert result["evidence"]["joint"]["ac"] is None


def test_component_gate_rejects_incomplete_aggregate_and_preserves_measured_gene_depth():
    raw = coverage.qualify(cached())
    raw["datasets"]["joint"]["coverage"]["components"].pop("genomes")
    assert outcomes(evaluate(raw))["PM2"]["status"] == "NOT_EVALUABLE"
    raw = cached()
    raw["datasets"]["joint"]["coverage"] = dict(available=True, adequate=True, mean=35, scope="gene", source="Synthetic gene depth")
    assert outcomes(evaluate(raw, "GN007"))["PM2"]["status"] == "MET"


@pytest.mark.parametrize("key,value", [("release", "unreviewed"), ("dataset", "gnomad_r4_non_ukb"),
    ("parser_version", "unknown"), ("reference_build", "GRCh37")])
def test_other_release_subset_parser_and_build_are_not_relabelled(key, value):
    raw = cached()
    raw[key] = value
    assert coverage.qualify(raw) is raw
