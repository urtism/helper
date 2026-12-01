"""Offline storage/read benchmark against the previous inline ACMG layout.

Replicates a gnomAD fixture over synthetic contexts; no clinical validation,
network, real run mutations or timing assertions. Reports both archive sizes.
"""
import argparse
import copy
import json
import os
from pathlib import Path
import sqlite3
import statistics
import tempfile
import time

from helper_next.core import acmg_classification as scoring
from helper_next.core import acmg_classification_store as store
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core.acmg_digest import digest
from helper_variants import gnomad_frequency as gnomad


def _bytes(filename):
    return sum(path.stat().st_size for path in (filename, Path(str(filename) + "-wal"), Path(str(filename) + "-shm")) if path.exists())


def _milliseconds(call, repeats=30):
    values = []
    for _ in range(repeats):
        start = time.perf_counter()
        call()
        values.append((time.perf_counter() - start) * 1000)
    return round(statistics.median(values), 3)


def benchmark(root, contexts=200, revisions=3, alleles=40):
    fixture = Path(__file__).resolve().parents[1] / "helper_next/tests/fixtures/gnomad_v4/frequency_4.1.1.json"
    raw = json.loads(fixture.read_text())["data"]["v0_all"]
    chromosome, position, reference, alternate = raw["variant_id"].split("-")
    parsed = gnomad._parse_response({"data": {"variant": raw}}, gnomad.DATASETS["GRCh38"],
                                  ("GRCh38", chromosome, int(position), reference, alternate), "")
    profile = dict(id="benchmark-only", gene="HGNC:1", disease="MONDO:1", inheritance="AUTOSOMAL_DOMINANT",
                   source="Synthetic benchmark, not clinical", version="benchmark", validated=True,
                   gnomad_releases=[gnomad.FREQUENCY_RELEASE], criteria={"BS1": dict(threshold=.001,
                   operator=">", metric="FAF95", minimum_an=2000, strength="STRONG")})
    shared = root / "shared.sqlite"
    os.environ["HELPER_ACMG_EVIDENCE_DB"] = str(shared)
    legacy_run, optimized_run = root / "legacy", root / "optimized"
    old = store.path(legacy_run)
    old.parent.mkdir(parents=True)
    identities = []
    with sqlite3.connect(old) as db:
        db.executescript("CREATE TABLE classification_revisions (identity_key TEXT,revision INTEGER,identity_json TEXT,signature TEXT,"
                         "payload_json TEXT,note TEXT,saved_at TEXT,content_hash TEXT,PRIMARY KEY(identity_key,revision));"
                         "CREATE TABLE classification_heads (identity_key TEXT PRIMARY KEY,variant_key TEXT,revision INTEGER,"
                         "classification TEXT,points INTEGER,requires_review INTEGER,saved_at TEXT);"
                         "CREATE INDEX classification_variant ON classification_heads(variant_key)")
        for index in range(contexts):
            identity = dict(sample="synthetic-" + str(index), assembly="GRCh38", chromosome=chromosome,
                            position=int(position) + index % alleles, reference=reference, alternate=alternate,
                            transcript="SYNTHETIC.1", gene="HGNC:1", disease="MONDO:1", inheritance=["AUTOSOMAL_DOMINANT"])
            identities.append(identity)
            source = copy.deepcopy(parsed)
            source["source_url"] = "https://example.invalid/allele/" + str(identity["position"])
            result = population.evaluate(identity, {"status": "AVAILABLE", "data": source}, profile)
            assessment = {**scoring.combine(result["criteria"]), "population_evidence": result}
            for revision in range(1, revisions + 1):
                note = str(revision)
                db.execute("INSERT INTO classification_revisions VALUES (?,?,?,?,?,?,?,?)", (
                    digest(identity)["value"], revision, json.dumps(identity), "signature", json.dumps(assessment, separators=(",", ":")),
                    note, "benchmark", digest(["signature", assessment, note])["value"]))
                store.save(optimized_run, identity, "signature", assessment, note, revision - 1, resolve_evidence=False)
            db.execute("INSERT INTO classification_heads VALUES (?,?,?,?,?,?,?)", (digest(identity)["value"], store.variant_key(identity),
                       revisions, assessment["classification"], assessment["total_points"], int(assessment["requires_review"]), "benchmark"))
    page = identities[:50]
    before, after = store.batch_summaries(legacy_run, page), store.batch_summaries(optimized_run, page)
    # Dates are intentionally different; all clinical data must be identical.
    for mapping in (before, after):
        for rows in mapping.values():
            for row in rows:
                row.pop("saved_at")
    assert before == after
    assert store.latest(legacy_run, identities[0])["assessment"] == store.latest(optimized_run, identities[0])["assessment"]
    profile_file = root / "profiles.json"
    profiles = [{**profile, "gene": "HGNC:" + str(index + 1)} for index in range(200)]
    profile_file.write_text(json.dumps(dict(schema_version=1, profiles=profiles)))
    os.environ["HELPER_ACMG_POPULATION_RULES"] = str(profile_file)
    def old_lookup():
        data = json.loads(profile_file.read_text())
        return [item for item in map(rules.validate, data["profiles"]) if item["gene"] == "HGNC:1"]
    rules.select(identities[0])
    with sqlite3.connect(shared) as db:
        objects = db.execute("SELECT COUNT(*) FROM evidence_objects").fetchone()[0]
    legacy_bytes = _bytes(old)
    optimized_bytes = _bytes(store.path(optimized_run)) + _bytes(shared)
    return dict(contexts=contexts, revisions_per_context=revisions, unique_alleles=min(alleles, contexts), shared_objects=objects,
                legacy_bytes=legacy_bytes, optimized_run_and_shared_bytes=optimized_bytes,
                reduction_percent=round((1 - optimized_bytes / legacy_bytes) * 100, 2),
                page_50_legacy_ms=_milliseconds(lambda: store.batch_summaries(legacy_run, page)),
                page_50_optimized_ms=_milliseconds(lambda: store.batch_summaries(optimized_run, page)),
                detail_compact_bytes=len(json.dumps(store.latest(optimized_run, identities[0], resolve_evidence=False)).encode()),
                detail_full_bytes=len(json.dumps(store.latest(optimized_run, identities[0])).encode()),
                registry_200_profiles_uncached_ms=_milliseconds(old_lookup),
                registry_200_profiles_cached_ms=_milliseconds(lambda: rules.select(identities[0])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contexts", type=int, default=200)
    parser.add_argument("--revisions", type=int, default=3)
    parser.add_argument("--alleles", type=int, default=40)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if min(args.contexts, args.revisions, args.alleles) < 1:
        parser.error("Counts must be positive")
    with tempfile.TemporaryDirectory(prefix="helper-acmg-benchmark-") as temporary:
        result = benchmark(Path(temporary), args.contexts, args.revisions, args.alleles)
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
