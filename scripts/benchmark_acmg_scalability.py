"""Offline capacity probe: real population saves, large heads and preparation SQL.

Synthetic fixtures only. Does not simulate whole-genome import, molecular ACMG
evaluation, API latency, concurrent users or cold operating-system caches.
"""
import argparse
from contextlib import closing
import json
import math
import os
from pathlib import Path
import random
import resource
import sqlite3
import sys
import tempfile
import time

from benchmark_acmg_storage import _bytes
from helper_next.core import acmg_classification as scoring
from helper_next.core import acmg_classification_store as worksheets
from helper_next.core import acmg_population as population
from helper_next.core import acmg_work_queue
from helper_next.core.acmg_digest import digest
from helper_variants import gnomad_frequency as gnomad
from helper_variants import store as variants


def timings(call, repeats=40):
    values = []
    for _ in range(repeats):
        start = time.perf_counter()
        call()
        values.append((time.perf_counter() - start) * 1000)
    values.sort()
    return dict(p50_ms=round(values[len(values) // 2], 3),
                p95_ms=round(values[math.ceil(len(values) * .95) - 1], 3))


def identity(index, per_sample):
    return dict(sample="synthetic-" + str(index // per_sample), assembly="GRCh38", chromosome="1",
                position=100000 + index, reference="A", alternate="G", transcript="SYNTHETIC.1",
                gene="HGNC:1", disease="MONDO:1", inheritance=["AUTOSOMAL_DOMINANT"])


def population_saves(root, count, samples):
    """Exercise evaluation and the existing transactional manual-save API."""
    fixture = Path(__file__).resolve().parents[1] / "helper_next/tests/fixtures/gnomad_v4/frequency_4.1.1.json"
    raw = json.loads(fixture.read_text())["data"]["v0_all"]
    chromosome, position, reference, alternate = raw["variant_id"].split("-")
    parsed = gnomad._parse_response({"data": {"variant": raw}}, gnomad.DATASETS["GRCh38"],
                                  ("GRCh38", chromosome, int(position), reference, alternate), "")
    profile = dict(id="benchmark-only", gene="HGNC:1", disease="MONDO:1", inheritance="AUTOSOMAL_DOMINANT",
                   source="Synthetic benchmark, not clinical", version="benchmark", validated=True,
                   gnomad_releases=[gnomad.FREQUENCY_RELEASE], criteria={"BS1": dict(threshold=.001,
                   operator=">", metric="FAF95", minimum_an=2000, strength="STRONG")})
    run, shared = root / "population", root / "shared.sqlite"
    os.environ["HELPER_ACMG_EVIDENCE_DB"] = str(shared)
    checkpoints = []
    start = time.perf_counter()
    for index in range(count):
        context = identity(index, count // samples)
        source = {**parsed, "source_url": "https://example.invalid/allele/" + str(context["position"])}
        result = population.evaluate(context, {"status": "AVAILABLE", "data": source}, profile)
        assessment = {**scoring.combine(result["criteria"]), "population_evidence": result}
        worksheets.save(run, context, "synthetic", assessment, resolve_evidence=False)
        if (index + 1) % 1000 == 0 or index + 1 == count:
            checkpoints.append(dict(contexts=index + 1, elapsed_seconds=round(time.perf_counter() - start, 3)))
            print("population", checkpoints[-1], flush=True)
    elapsed = time.perf_counter() - start
    rng = random.Random(42)
    def page():
        contexts = [identity(index, count // samples) for index in rng.sample(range(count), min(50, count))]
        assert sum(map(len, worksheets.batch_summaries(run, contexts).values())) == len(contexts)
    with closing(sqlite3.connect(shared)) as db:
        objects = db.execute("SELECT kind,COUNT(*),SUM(raw_bytes),SUM(length(payload)) FROM evidence_objects GROUP BY kind").fetchall()
    compact = worksheets.latest(run, identity(0, count // samples), resolve_evidence=False)
    expanded = worksheets.latest(run, identity(0, count // samples))
    assert expanded["assessment"]["population_evidence"]["identity"] == identity(0, count // samples)
    return dict(samples=samples, contexts=count, unique_alleles=count, revisions_per_context=1,
                elapsed_seconds=round(elapsed, 3), contexts_per_second=round(count / elapsed, 2), checkpoints=checkpoints,
                run_bytes=_bytes(worksheets.path(run)), shared_bytes=_bytes(shared),
                objects=[dict(kind=row[0], count=row[1], raw_bytes=row[2], compressed_payload_bytes=row[3]) for row in objects],
                raw_gnomad_cache_payload_bytes=len(json.dumps(parsed, sort_keys=True, separators=(",", ":")).encode()),
                random_page_50=timings(page), compact_detail_bytes=len(json.dumps(compact).encode()),
                expanded_detail_bytes=len(json.dumps(expanded).encode()))


def heads_probe(root, count, samples):
    """Materialize only heads using the production schema, not full assessments."""
    run = root / "heads"
    filename = worksheets.path(run)
    filename.parent.mkdir(parents=True)
    per_sample = math.ceil(count / samples)
    rng = random.Random(43)
    checkpoints = []
    with closing(sqlite3.connect(filename)) as db:
        worksheets._initialize(db)
        for start in range(0, count, 5000):
            rows = []
            for index in range(start, min(start + 5000, count)):
                context = identity(index, per_sample)
                rows.append((digest(context)["value"], worksheets.variant_key(context), 1, "UNCERTAIN_SIGNIFICANCE", 0, 0,
                             "synthetic", json.dumps(context, sort_keys=True), "[]"))
            with db:
                db.executemany("INSERT INTO classification_heads VALUES (?,?,?,?,?,?,?,?,?)", rows)
            completed = start + len(rows)
            if completed in {10000, 100000, 1000000, count}:
                def page():
                    contexts = [identity(index, per_sample) for index in rng.sample(range(completed), min(50, completed))]
                    assert sum(map(len, worksheets.batch_summaries(run, contexts).values())) == len(contexts)
                checkpoints.append(dict(heads=completed, database_bytes=_bytes(filename), random_page_50=timings(page)))
                print("heads", checkpoints[-1], flush=True)
        query_plan = [row[3] for row in db.execute("EXPLAIN QUERY PLAN SELECT variant_key,identity_json FROM classification_heads WHERE variant_key IN (?)", ("synthetic",))]
    return dict(checkpoints=checkpoints, query_plan=query_plan)


def preparation_probe(root, count, samples):
    """Time the actual next-batch SELECT over synthetic calls and real indexes."""
    filename = root / "calls.sqlite"
    per_sample = count // samples
    with closing(sqlite3.connect(filename)) as db:
        db.executescript(variants.SCHEMA)
        # All samples share these alleles; the calls still contain count rows.
        with db:
            db.executemany("INSERT INTO analyses(id,analysis_key,run_id,sample_id) VALUES (?,?,1,?)",
                           [(index, "synthetic-" + str(index), index) for index in range(1, samples + 1)])
            db.executemany("INSERT INTO variants(id,reference_build,chromosome,position,reference,alternate) VALUES (?,'GRCh38','1',?,'A','G')",
                           [(index, index) for index in range(1, per_sample + 1)])
        for sample in range(1, samples + 1):
            with db:
                db.executemany("INSERT INTO calls(analysis_id,variant_id) VALUES (?,?)", ((sample, index) for index in range(1, per_sample + 1)))
        sql = ("SELECT DISTINCT a.sample_id,c.variant_id FROM calls c JOIN analyses a ON a.id=c.analysis_id "
               "JOIN variants v ON v.id=c.variant_id WHERE (a.sample_id>? OR (a.sample_id=? AND c.variant_id>?)) AND "
               + variants.SEQUENCE_VARIANT_FILTER + " ORDER BY a.sample_id,c.variant_id LIMIT 50")
        points = [(0, 0, 0), (samples // 2, samples // 2, per_sample // 2), (samples, samples, max(0, per_sample - 50))]
        probes = []
        for point in points:
            result = db.execute(sql, point).fetchall()
            probes.append(dict(after_sample=point[0], after_variant=point[2], returned=len(result),
                               timing=timings(lambda: db.execute(sql, point).fetchall(), repeats=5)))
        plan = [row[3] for row in db.execute("EXPLAIN QUERY PLAN " + sql, points[1])]
        count_sql = ("SELECT COUNT(*) FROM (SELECT DISTINCT a.sample_id,c.variant_id FROM calls c "
                     "JOIN analyses a ON a.id=c.analysis_id JOIN variants v ON v.id=c.variant_id WHERE "
                     + variants.SEQUENCE_VARIANT_FILTER + ")")
        assert db.execute(count_sql).fetchone()[0] == count
        count_timing = timings(lambda: db.execute(count_sql).fetchone(), repeats=3)
        base_bytes = _bytes(filename)
        # Counterfactual in this disposable database only: materialize membership
        # once, then resume directly from its ordered primary key.
        start = time.perf_counter()
        with db:
            db.execute("CREATE TABLE synthetic_jobs(sample_id INTEGER,variant_id INTEGER,PRIMARY KEY(sample_id,variant_id)) WITHOUT ROWID")
            db.execute("INSERT INTO synthetic_jobs SELECT DISTINCT a.sample_id,c.variant_id FROM calls c "
                       "JOIN analyses a ON a.id=c.analysis_id JOIN variants v ON v.id=c.variant_id WHERE "
                       + variants.SEQUENCE_VARIANT_FILTER)
        build_seconds = time.perf_counter() - start
        direct_sql = "SELECT sample_id,variant_id FROM synthetic_jobs WHERE (sample_id,variant_id)>(?,?) ORDER BY sample_id,variant_id LIMIT 50"
        direct_probes = []
        for point in points:
            parameters = (point[0], point[2])
            assert db.execute(direct_sql, parameters).fetchall() == db.execute(sql, point).fetchall()
            direct_probes.append(dict(after_sample=point[0], after_variant=point[2],
                                      timing=timings(lambda: db.execute(direct_sql, parameters).fetchall())))
        direct_plan = [row[3] for row in db.execute("EXPLAIN QUERY PLAN " + direct_sql, (0, 0))]
        experimental_bytes = _bytes(filename) - base_bytes
        db.row_factory = sqlite3.Row
        queue = acmg_work_queue.WorkQueue(db)
        start = time.perf_counter()
        queue.initialize("synthetic-benchmark-only")
        assert queue.build(lambda: False)
        assert queue.stats()["total"] == count
        queue_build_seconds = time.perf_counter() - start
        queue_bytes = _bytes(filename) - base_bytes - experimental_bytes
        pending_query = timings(queue.next_batch)
        def dispatch_acknowledge():
            queue.synchronize()
            batch = queue.next_batch()
            assert batch
            queue.acknowledge([(row, 0) for row in batch])
        dispatch_timing = timings(dispatch_acknowledge, repeats=min(40, math.ceil(count / 50)))
        queue_plan = [row[3] for row in db.execute("EXPLAIN QUERY PLAN " + acmg_work_queue.NEXT_BATCH_SQL, (50,))]
        queue_stats = queue.stats()
    return dict(samples=samples, calls=count, unique_alleles=per_sample, database_bytes_before_worklist=base_bytes,
                batch_50=probes, query_plan=plan, initial_count=count_timing,
                experimental_worklist=dict(build_seconds=round(build_seconds, 3),
                    additional_database_bytes=experimental_bytes, batch_50=direct_probes, query_plan=direct_plan),
                production_queue=dict(build_seconds=round(queue_build_seconds, 3), additional_database_bytes=queue_bytes,
                    next_50=pending_query, dispatch_and_durable_ack_50=dispatch_timing, query_plan=queue_plan,
                    total=queue_stats["total"], completed=queue_stats["completed"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=100)
    parser.add_argument("--contexts", type=int, default=2000)
    parser.add_argument("--heads", type=int, default=1000000)
    parser.add_argument("--calls", type=int, default=1000000)
    parser.add_argument("--probe", choices=("all", "preparation"), default="all")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if min(args.samples, args.contexts, args.heads, args.calls) < 1:
        parser.error("Counts must be positive")
    if args.contexts % args.samples or args.calls % args.samples:
        parser.error("Contexts and calls must be multiples of samples")
    previous = os.environ.get("HELPER_ACMG_EVIDENCE_DB")
    try:
        with tempfile.TemporaryDirectory(prefix="helper-acmg-scalability-") as temporary:
            root = Path(temporary)
            result = {}
            if args.probe == "all":
                result.update(population=population_saves(root, args.contexts, args.samples),
                              heads=heads_probe(root, args.heads, args.samples))
            result["preparation"] = preparation_probe(root, args.calls, args.samples)
            result["peak_process_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            result["environment"] = dict(python=sys.version.split()[0], sqlite=sqlite3.sqlite_version,
                                         visible_cpus=len(os.sched_getaffinity(0)))
        args.output.write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result, indent=2))
    finally:
        if previous is None:
            os.environ.pop("HELPER_ACMG_EVIDENCE_DB", None)
        else:
            os.environ["HELPER_ACMG_EVIDENCE_DB"] = previous


if __name__ == "__main__":
    main()
