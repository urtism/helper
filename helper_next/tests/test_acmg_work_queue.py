"""Durable queue membership, targeted input invalidation and crash recovery."""
import copy
import json
import sqlite3

import pytest

from helper_next.core import acmg_automatic_store as automatic
from helper_next.core import acmg_work_queue as queue_module
from helper_next.core.acmg_cache_writer import CacheWriteError
from helper_variants import store
from test_variant_query import query_store


def finish(queue):
    while rows := queue.next_batch():
        queue.acknowledge([(row, 0) for row in rows])


def keys(rows):
    return [(row["sample_id"], row["variant_id"]) for row in rows]


def ready(database):
    with queue_module.connect(database) as queue:
        queue.initialize("sources-v1")
        assert queue.build(lambda: False)
        queue.synchronize()


def test_build_is_bounded_resumable_and_deduplicates_callers_and_analyses(tmp_path, monkeypatch):
    database, sample, _ = query_store(tmp_path)
    with store.connect(database) as db:
        analysis = db.execute("SELECT id FROM analyses WHERE sample_id=?", (sample,)).fetchone()[0]
        store.record_call(db, analysis, 1, "other-caller", "0/1")
        duplicate = store.register_analysis(db, "duplicate", 1, sample, "proband")
        store.record_call(db, duplicate, 1, "GATK", "0/1")
        invalid = store.get_or_create_variant(db, "GRCh38", "1", 100, "A", "*")
        store.record_call(db, analysis, invalid, "GATK", "0/1")
    monkeypatch.setattr(queue_module, "BUILD_BATCH_SIZE", 2)
    stopped = []
    with queue_module.connect(database) as queue:
        queue.initialize("sources-v1")
        assert not queue.build(lambda: bool(stopped), lambda: stopped.append(queue.stats()))
        assert queue.stats()["total"] == 2
        assert queue.stats()["build_variant"] == 2
    ready(database)
    with queue_module.connect(database) as queue:
        assert queue.stats()["total"] == 6
        assert keys(queue.next_batch()) == [(sample, variant) for variant in range(1, 6)] + [(2, 1)]
        assert queue.stats()["building"] == 0


def test_acknowledgements_survive_lost_checkpoints_and_are_idempotent(tmp_path):
    database, *_ = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        completed = queue.next_batch()[:2]
        queue.acknowledge([(completed[0], 2), (completed[1], 0)])
        queue.acknowledge([(completed[0], 2)])
        assert queue.stats()["completed"] == queue.stats()["errors"] == 2
    with queue_module.connect(database) as queue:
        queue.initialize("sources-v1")
        assert len(queue.next_batch()) == 4
        assert not set(keys(completed)).intersection(keys(queue.next_batch()))
        finish(queue)
        assert queue.stats()["total"] == queue.stats()["completed"] == 6
        queue.initialize("sources-v2")
        assert queue.stats()["completed"] == queue.stats()["errors"] == 0
        assert len(queue.next_batch()) == 6
        finish(queue)
        queue.initialize("sources-v2", reset=True)
        assert len(queue.next_batch()) == 6


def test_annotation_edit_reopens_only_carriers_and_rejects_inflight_result(tmp_path):
    database, first, second = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        inflight = queue.next_batch()[0]
        finish(queue)
    with store.connect(database) as db:
        db.execute("UPDATE annotations SET impact='HIGH' WHERE variant_id=1")
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(first, 1), (second, 1)]
        assert queue.stats()["completed"] == 4
        queue.acknowledge([(inflight, 0)])
        assert queue.stats()["completed"] == 4
        newly_inflight = queue.next_batch()[0]
    with store.connect(database) as db:
        db.execute("UPDATE annotations SET impact='LOW' WHERE variant_id=1")
    with queue_module.connect(database) as queue:
        # The edit's receipt alone blocks an acknowledgement, even before sync.
        queue.acknowledge([(newly_inflight, 0)])
        assert queue.stats()["completed"] == 4


def test_call_edits_and_removal_affect_only_the_specific_sample_job(tmp_path):
    database, first, second = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        finish(queue)
    with store.connect(database) as db:
        db.execute("UPDATE calls SET depth=99 WHERE analysis_id=(SELECT id FROM analyses WHERE sample_id=?)", (second,))
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(second, 1)]
        finish(queue)
    with store.connect(database) as db:
        db.execute("DELETE FROM calls WHERE analysis_id=(SELECT id FROM analyses WHERE sample_id=?)", (second,))
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert queue.stats()["completed"] == queue.stats()["total"] == 5
        assert not queue.next_batch()


def test_population_bindings_and_noop_updates_do_not_invalidate_jobs(tmp_path):
    database, first, second = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        finish(queue)
        previous = queue.stats()["input_revision"]
    with store.connect(database) as db:
        db.execute("UPDATE calls SET depth=depth")
        value = json.loads(db.execute("SELECT metadata_json FROM variants WHERE id=1").fetchone()[0])
        value["gnomad_enrichment"] = {"retrieved_at": "today"}
        db.execute("UPDATE variants SET metadata_json=? WHERE id=1", (json.dumps(value),))
    with queue_module.connect(database) as queue:
        assert queue.stats()["input_revision"] == previous
        queue.synchronize()
        assert not queue.next_batch()
    with store.connect(database) as db:
        value["vcf_id"] = "changed"
        db.execute("UPDATE variants SET metadata_json=? WHERE id=1", (json.dumps(value),))
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(first, 1), (second, 1)]


def test_membership_updates_below_old_cursor_and_handles_unsupported_alleles(tmp_path):
    database, first, second = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        finish(queue)
    with store.connect(database) as db:
        analysis = db.execute("SELECT id FROM analyses WHERE sample_id=?", (second,)).fetchone()[0]
        store.record_call(db, analysis, 2, "GATK", "0/1")
        db.execute("UPDATE variants SET alternate='*' WHERE id=1")
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(second, 2)]
        assert queue.stats()["total"] == 5 and queue.stats()["completed"] == 4


def test_analysis_reassignment_and_release_edit_reconcile_membership(tmp_path):
    database, first, second = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        finish(queue)
    with store.connect(database) as db:
        third = store.register_sample(db, "third", "Third")
        db.execute("UPDATE analyses SET sample_id=? WHERE sample_id=?", (third, second))
        db.execute("UPDATE annotation_releases SET resources_json='{}' WHERE id=1")
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(third, 1)]
        finish(queue)
    with store.connect(database) as db:
        db.execute("UPDATE annotation_releases SET resources_json=? WHERE id=1", (json.dumps({"version": "changed"}),))
    with queue_module.connect(database) as queue:
        queue.synchronize()
        assert keys(queue.next_batch()) == [(first, 1), (first, 2), (first, 3), (third, 1)]


def test_rolled_back_edits_leave_no_dirty_receipts_or_revision_changes(tmp_path):
    database, *_ = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        finish(queue)
        previous = queue.stats()
    with pytest.raises(RuntimeError):
        with store.connect(database) as db:
            db.execute("UPDATE annotations SET impact='HIGH'")
            raise RuntimeError("rollback")
    with queue_module.connect(database) as queue:
        assert queue.stats() == previous
        assert not queue.db.execute("SELECT 1 FROM acmg_job_changes LIMIT 1").fetchone()


def test_next_batch_uses_pending_index_and_never_visits_calls(tmp_path):
    database, *_ = query_store(tmp_path)
    ready(database)
    with queue_module.connect(database) as queue:
        plan = [row[3] for row in queue.db.execute("EXPLAIN QUERY PLAN " + queue_module.NEXT_BATCH_SQL, (50,))]
        assert any("acmg_jobs_pending" in row for row in plan)
        assert not any("TEMP B-TREE" in row or "calls" in row for row in plan)
        # Loading and acknowledging jobs must not require a readable calls table.
        def authorizer(action, table, *_):
            return sqlite3.SQLITE_DENY if action == sqlite3.SQLITE_READ and table == "calls" else sqlite3.SQLITE_OK
        queue.db.set_authorizer(authorizer)
        finish(queue)
        assert queue.stats()["completed"] == 6


def test_coordinator_reuses_durable_progress_with_an_empty_or_old_json_cursor(tmp_path, monkeypatch):
    database, first, second = query_store(tmp_path)
    monkeypatch.setattr(automatic, "queue_revision", lambda *args: "sources-v1")
    record = dict(id="RUN", run_dir=tmp_path)
    evaluated = []
    def evaluate(payload):
        evaluated.append((payload["sample_id"], payload["variant_id"]))
        return {"automatic": []}
    automatic.prepare_run(database, record, evaluate, {}, lambda: None, lambda: False, workers=1)
    assert len(evaluated) == 6
    evaluated.clear()
    with store.connect(database) as db:
        db.execute("UPDATE annotations SET impact='HIGH' WHERE variant_id=1")
    state = dict(attempted=6, after_sample=999, after_variant=999)
    automatic.prepare_run(database, record, evaluate, state, lambda: None, lambda: False, workers=1)
    assert evaluated == [(first, 1), (second, 1)]
    assert state["attempted"] == state["total"] == 6 and state["status"] == "complete"
    evaluated.clear()
    automatic.prepare_run(database, record, evaluate, {}, lambda: None, lambda: False, workers=1)
    assert not evaluated


def test_writer_failure_leaves_jobs_pending_for_recovery(tmp_path, monkeypatch):
    database, *_ = query_store(tmp_path)
    monkeypatch.setattr(automatic, "queue_revision", lambda *args: "sources-v1")
    def fail(payload):
        raise CacheWriteError("result commit failed")
    with pytest.raises(CacheWriteError):
        automatic.prepare_run(database, dict(id="RUN", run_dir=tmp_path), fail, {}, lambda: None, lambda: False, workers=1)
    with queue_module.connect(database) as queue:
        assert queue.stats()["completed"] == 0
        assert len(queue.next_batch()) == 6


def test_checkpoint_failure_after_result_acknowledgement_does_not_repeat_jobs(tmp_path, monkeypatch):
    database, *_ = query_store(tmp_path)
    monkeypatch.setattr(automatic, "queue_revision", lambda *args: "sources-v1")
    state, evaluated = {}, []
    def checkpoint():
        if state["attempted"]:
            raise OSError("checkpoint unavailable")
    def evaluate(payload):
        evaluated.append(copy.deepcopy(payload))
        return {"automatic": []}
    record = dict(id="RUN", run_dir=tmp_path)
    with pytest.raises(OSError, match="checkpoint unavailable"):
        automatic.prepare_run(database, record, evaluate, state, checkpoint, lambda: False, workers=1)
    assert len(evaluated) == 6
    automatic.prepare_run(database, record, evaluate, {}, lambda: None, lambda: False, workers=1)
    assert len(evaluated) == 6


def test_missing_result_archive_reopens_completed_work(tmp_path, monkeypatch):
    database, *_ = query_store(tmp_path)
    monkeypatch.setattr(automatic, "queue_revision", lambda *args: "sources-v1")
    evaluated = []
    def evaluate(payload):
        evaluated.append(payload)
        return {"automatic": []}
    record = dict(id="RUN", run_dir=tmp_path)
    automatic.prepare_run(database, record, evaluate, {}, lambda: None, lambda: False, workers=1)
    assert automatic.queue_current(database, record)
    automatic.pvs1.path(tmp_path).unlink()
    assert not automatic.queue_current(database, record)
    automatic.prepare_run(database, record, evaluate, {}, lambda: None, lambda: False, workers=1)
    assert len(evaluated) == 12 and automatic.queue_current(database, record)
