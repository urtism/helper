"""Exact-allele historical non-cancer cohorts, isolated from the v4 cache.

Only explicit acquisition does HTTP/projection work. Successful immutable-release
records are reused across genes/runs; failures retry after the shared backoff.
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sqlite3

from helper_variants import gnomad_frequency as g, liftover
from helper_variants.acquisition import SingleFlight


VERSION = "gnomad-non-cancer-1"
SOURCES = {
    "v2_1_1_exomes": dict(release="2.1.1", dataset="gnomad_r2_1_non_cancer", product="exomes", field="exome", build="GRCh37", parent="gnomad_r2_1", coverage_release="2.1"),
    "v3_1_2_genomes": dict(release="3.1.2", dataset="gnomad_r3_non_cancer", product="genomes", field="genome", build="GRCh38", parent="gnomad_r3", coverage_release="3.0.1"),
}
CONTEXTS = {("HGNC:583", "MONDO:0021056"): ("v2_1_1_exomes",),
            ("HGNC:1100", "MONDO:0700268"): tuple(SOURCES),
            ("HGNC:1101", "MONDO:0700269"): tuple(SOURCES)}
_flights = SingleFlight()
_workers = ThreadPoolExecutor(max_workers=2, thread_name_prefix="helper-non-cancer")
COUNTS = "ac an filters flags homozygote_count hemizygote_count populations { id ac an homozygote_count hemizygote_count } faf95 { popmax popmax_population }"


def required_sources(identity):
    if identity.get("inheritance") != ["AUTOSOMAL_DOMINANT"]:
        return ()
    return CONTEXTS.get((identity.get("gene"), identity.get("disease")), ())


def _identity(identity):
    return {key: identity[key] for key in ("assembly", "chromosome", "position", "reference", "alternate")}


def _key(identity, name):
    return json.dumps([VERSION, name, _identity(identity)], sort_keys=True, separators=(",", ":"))


def matches(value, identity, name):
    expected = SOURCES[name]
    if not isinstance(value, dict):
        return False
    if (value.get("query_identity") != _identity(identity) or value.get("release") != expected["release"]
            or value.get("source_dataset") != expected["dataset"] or value.get("adapter_version") != VERSION):
        return False
    if value.get("status") != "AVAILABLE":
        return True
    original = dict(zip(("reference_build", "chromosome", "position", "reference", "alternate"),
                       g._allele(*(identity[k] for k in ("assembly", "chromosome", "position", "reference", "alternate")))))
    actual = value.get("source_allele") or {}
    if original["reference_build"] == expected["build"]:
        return actual == original
    projection = value.get("projection") or {}
    return (projection.get("status") == "mapped" and projection.get("validation", {}).get("status") == "contextual_allele"
            and all(projection.get("source", {}).get(k) == v for k, v in original.items())
            and actual.get("reference_build") == expected["build"]
            and all(projection.get("target", {}).get(k) == v for k, v in actual.items()))


def _read(database, key):
    if not database.is_file():
        return None
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE name='non_cancer_frequencies'").fetchone():
            return None
        row = db.execute("SELECT payload FROM non_cancer_frequencies WHERE cache_key=?", (key,)).fetchone()
    return json.loads(row[0]) if row else None


def _store(database, key, value):
    database.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(database, timeout=30) as db:
        db.execute("CREATE TABLE IF NOT EXISTS non_cancer_frequencies (cache_key TEXT PRIMARY KEY, payload TEXT NOT NULL)")
        db.execute("INSERT INTO non_cancer_frequencies VALUES (?,?) ON CONFLICT(cache_key) DO UPDATE SET payload=excluded.payload",
                   (key, json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)))


def _ready(value):
    if not isinstance(value, dict) or not value:
        return False
    if value.get("status") == "AVAILABLE" and not value.get("coverage_error"):
        return True
    try:
        acquired = datetime.fromisoformat(value["retrieved_at"].replace("Z", "+00:00"))
        return (datetime.now(timezone.utc) - acquired).total_seconds() < g.ERROR_RETRY_SECONDS
    except (KeyError, TypeError, ValueError):
        return False


def lookup(identity, *, database=None, fetch=False, timeout=12):
    """SourceManager already validates identity; never accept a client source ID."""
    database = Path(database or g.cache_path())
    names = required_sources(identity)
    def one(name):
        key = _key(identity, name)
        value = _read(database, key)
        expected = SOURCES[name]
        if value and not matches(value, identity, name):
            value = None
        if not fetch or _ready(value):
            return value or dict(status="NOT_QUERIED", release=expected["release"], datasets={})
        def acquire():
            # Recheck after claiming a shared flight.
            current = _read(database, key)
            if current and matches(current, identity, name) and _ready(current):
                return current
            result = _fetch(identity, name, timeout)
            _store(database, key, result)
            return result
        return _flights.run((str(database.resolve()), key), acquire)
    if fetch and not os.environ.get("HELPER_GNOMAD_OFFLINE", "").lower() in {"1", "true", "yes"}:
        futures = {name: _workers.submit(one, name) for name in names}
        cohorts = {name: future.result() for name, future in futures.items()}
    else:
        # Offline reads must not enqueue work or create a cache.
        fetch = False
        cohorts = {name: one(name) for name in names}
    return dict(source_id="gnomad_non_cancer", status="AVAILABLE" if any(c["status"] == "AVAILABLE" for c in cohorts.values()) else "NOT_QUERIED",
                data=dict(release="historical_non_cancer", adapter_version=VERSION, query_identity=_identity(identity), cohorts=cohorts),
                cache_policy="exact allele / immutable release / non-cancer cohort", freshness="FRESH" if cohorts else "UNKNOWN")


def _fetch(identity, name, timeout):
    source = SOURCES[name]
    result = dict(status="ERROR", release=source["release"], adapter_version=VERSION, source_dataset=source["dataset"],
                  query_identity=_identity(identity), datasets={}, retrieved_at=datetime.now(timezone.utc).isoformat(),
                  provenance=dict(release_verified_in_response=False, release_basis="https://gnomad.broadinstitute.org/downloads#v2" if name == "v2_1_1_exomes" else "https://gnomad.broadinstitute.org/news/2021-10-gnomad-v3-1-2-minor-release/"))
    try:
        locus = dict(zip(("reference_build", "chromosome", "position", "reference", "alternate"),
                         g._allele(*(identity[k] for k in ("assembly", "chromosome", "position", "reference", "alternate")))))
        if locus["reference_build"] != source["build"]:
            projection = liftover.project_variant(*(locus[k] for k in ("reference_build", "chromosome", "position", "reference", "alternate")), timeout=timeout)
            result["projection"] = projection
            if projection.get("status") != "mapped" or projection.get("validation", {}).get("status") != "contextual_allele":
                raise g.GnomadFrequencyError("Proiezione allelica univoca non disponibile")
            locus = projection["target"]
        if locus["reference_build"] != source["build"]:
            raise g.GnomadFrequencyError("Assembly del dataset storico non corrispondente")
        variant_id = "{chromosome}-{position}-{reference}-{alternate}".format(**locus)
        result.update(source_allele={key: locus[key] for key in ("reference_build", "chromosome", "position", "reference", "alternate")},
                      source_url=f"{g.SOURCE_URL}variant/{variant_id}?dataset={source['dataset']}")
        field = source["field"]
        query = f"query Historical($id: String!) {{ variant(variantId: $id, dataset: {source['dataset']}) {{ variant_id reference_genome chrom pos ref alt flags coverage {{ {field} {{ mean median over_20 }} }} {field} {{ {COUNTS} }} }} }}"
        response = g._request_graphql(query, {"id": variant_id}, timeout)
        errors = response.get("errors") or []
        variant = (response.get("data") or {}).get("variant")
        # This endpoint uses an unpathed UserVisibleError for an exact lookup
        # miss. Any other error, missing alias or contradictory record fails.
        not_found = bool(errors) and all(str(e.get("message", "")).strip().lower() in {
            "variant not found", "variant not found in selected subset."} for e in errors)
        if "variant" not in (response.get("data") or {}) or errors and not not_found or variant is not None and errors:
            raise g.GnomadFrequencyError("Risposta storica incompleta o con errori")
        if variant is not None and (variant.get("variant_id") != variant_id or variant.get("reference_genome") != source["build"]
                or any(variant.get(k) != locus[v] for k, v in (("chrom", "chromosome"), ("pos", "position"), ("ref", "reference"), ("alt", "alternate")))):
            raise g.GnomadFrequencyError("Identità allelica del dataset storico discordante")
        if variant is not None and (field not in variant or "coverage" not in variant):
            raise g.GnomadFrequencyError("Prodotto o copertura assenti dalla risposta storica")
        raw = (variant or {}).get(field)
        row = g._product(raw, ((variant or {}).get("coverage") or {}).get(field))
        row.update(subset="non_cancer", release=source["release"], source_dataset=source["dataset"], source_allele=result["source_allele"])
        row["coverage"].update(scope="site", coverage_release=source["coverage_release"], subset="all",
                               source="gnomAD browser coverage (parent cohort)")
        result.update(status="AVAILABLE", variant_flags=(variant or {}).get("flags") or [],
                      retrieval_status="FOUND" if raw is not None else "NOT_FOUND", exact_lookup_complete=True,
                      datasets={source["product"]: row})
        result["lookup_digest"] = hashlib.sha256(json.dumps(response, sort_keys=True).encode()).hexdigest()
        # Coverage around absent substitutions is fetched independently. Never
        # manufacture AC/AN or pretend parent coverage is non-cancer coverage.
        if raw is None and len(locus["reference"]) == len(locus["alternate"]) == 1:
            _regional(result, source, locus, timeout)
        return result
    except (OSError, ValueError, TypeError, KeyError, g.GnomadFrequencyError) as exc:
        result.update(status="ERROR", error=str(exc))
        return result


def _regional(result, source, locus, timeout):
    context = g._region_coverage_context(("GRCh38", locus["chromosome"], locus["position"], locus["reference"], locus["alternate"]))
    context["reference_build"] = source["build"]
    query = f"query HistoricalCoverage($chrom: String!, $start: Int!, $stop: Int!) {{ region(chrom: $chrom, start: $start, stop: $stop, reference_genome: {source['build']}) {{ chrom start stop reference_genome coverage(dataset: {source['parent']}) {{ {source['field']} {{ pos mean over_20 }} }} }} }}"
    response = g._request_graphql(query, {"chrom": locus["chromosome"], "start": context["start"], "stop": context["stop"]}, timeout)
    region = (response.get("data") or {}).get("region")
    if response.get("errors") or not isinstance(region, dict) or any(region.get(k) != v for k, v in (
            ("chrom", locus["chromosome"]), ("start", context["start"]), ("stop", context["stop"]), ("reference_genome", source["build"]))):
        result["coverage_error"] = "Copertura regionale indipendente non disponibile o discordante"
        return
    if source["field"] not in (region.get("coverage") or {}) or not isinstance(region["coverage"][source["field"]], list):
        result["coverage_error"] = "Prodotto di copertura regionale mancante dalla risposta"
        return
    fact = g._summarize_region_coverage((region.get("coverage") or {}).get(source["field"]), context)
    fact.update(scope="region", start=context["start"], stop=context["stop"], reference_build=source["build"],
                coverage_release=source["coverage_release"], subset="all", source="gnomAD browser coverage (parent cohort)",
                source_dataset=source["parent"], source_url=g.API_URL,
                response_digest=hashlib.sha256(json.dumps(response, sort_keys=True).encode()).hexdigest())
    result["datasets"][source["product"]]["coverage"] = fact
