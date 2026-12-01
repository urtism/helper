"""Shared evidence, legacy compatibility, fast heads and bounded registry cache."""
import copy
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sqlite3

import pytest

from helper_next.core import acmg_classification as scoring
from helper_next.core import acmg_classification_store as store
from helper_next.core import acmg_evidence_store as objects
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as registry
from helper_next.core.acmg_digest import digest
from test_acmg_population import identity, profile, packet


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(tmp_path / "public.sqlite"))


def assessment(context):
    result = population.evaluate(context, packet(), profile())
    return {**scoring.combine(result["criteria"]), "population_evidence": result}


def context(**changes):
    return {**identity(), "sample": "private-sample", "transcript": "PRIVATE-TX.1", **changes}


def legacy(run_dir, clinical_identity, value, revisions=1):
    filename = store.path(run_dir)
    filename.parent.mkdir(parents=True, exist_ok=True)
    key = digest(clinical_identity)["value"]
    with sqlite3.connect(filename) as db:
        db.executescript("CREATE TABLE classification_revisions (identity_key TEXT,revision INTEGER,identity_json TEXT,signature TEXT,"
                         "payload_json TEXT,note TEXT,saved_at TEXT,content_hash TEXT,PRIMARY KEY(identity_key,revision));"
                         "CREATE TABLE classification_heads (identity_key TEXT PRIMARY KEY,variant_key TEXT,revision INTEGER,"
                         "classification TEXT,points INTEGER,requires_review INTEGER,saved_at TEXT);"
                         "CREATE INDEX classification_variant ON classification_heads(variant_key)")
        for revision in range(1, revisions + 1):
            note = str(revision)
            db.execute("INSERT INTO classification_revisions VALUES (?,?,?,?,?,?,?,?)", (
                key, revision, json.dumps(clinical_identity), "signature", json.dumps(value), note, "original-date",
                digest(["signature", value, note])["value"]))
        db.execute("INSERT INTO classification_heads VALUES (?,?,?,?,?,?,?)", (
            key, store.variant_key(clinical_identity), revisions, value["classification"], value["total_points"], 0, "original-date"))
    return filename


def test_no_archive_is_created_by_read_or_failed_lookup(tmp_path):
    assert store.latest(tmp_path, context()) is None
    with pytest.raises(ValueError): objects.get_many([("population_source", "0" * 64)])
    assert not objects.path().exists()


def test_public_objects_are_deduplicated_across_samples_transcripts_revisions_and_runs(tmp_path):
    for run in (tmp_path / "run1", tmp_path / "run2"):
        for index in range(3):
            clinical_identity = context(sample="private-sample-" + str(index), transcript="PRIVATE-TX." + str(index))
            value = assessment(clinical_identity)
            for revision in range(3):
                result = store.save(run, clinical_identity, "signature", value, str(revision), revision)
            assert result["assessment"] == value and result["revision"] == 3
    with sqlite3.connect(objects.path()) as db:
        assert db.execute("SELECT COUNT(*) FROM evidence_objects").fetchone()[0] == 2
        ids = db.execute("SELECT kind,object_id FROM evidence_objects").fetchall()
    text = json.dumps(list(objects.get_many(ids).values()))
    assert "private-sample" not in text and "PRIVATE-TX" not in text
    compact = store.latest(run, clinical_identity, resolve_evidence=False)
    assert "evidence" not in compact["assessment"]["population_evidence"]
    assert "profile" not in compact["assessment"]["population_evidence"]


def test_releases_and_changed_counts_create_new_immutable_objects(tmp_path):
    clinical_identity = context()
    value = assessment(clinical_identity)
    store.save(tmp_path, clinical_identity, "signature", value)
    changed = copy.deepcopy(value)
    changed["population_evidence"]["release"] = "new-release"
    store.save(tmp_path, clinical_identity, "signature", changed, expected_revision=1)
    with sqlite3.connect(objects.path()) as db:
        assert db.execute("SELECT COUNT(*) FROM evidence_objects").fetchone()[0] == 3
        with pytest.raises(sqlite3.IntegrityError, match="Immutable"):
            db.execute("UPDATE evidence_objects SET kind='modified'")
        with pytest.raises(sqlite3.IntegrityError, match="Immutable"):
            db.execute("DELETE FROM evidence_objects")


def test_migration_preserves_exact_assessments_content_hashes_dates_and_revision_numbers(tmp_path):
    clinical_identity = context()
    value = assessment(clinical_identity)
    filename = legacy(tmp_path, clinical_identity, value, revisions=5)
    original = store.latest(tmp_path, clinical_identity)
    with sqlite3.connect(filename) as db:
        hashes = db.execute("SELECT content_hash FROM classification_revisions ORDER BY revision").fetchall()
    assert store.batch_summaries(tmp_path, [clinical_identity])
    assert store.optimize(tmp_path, batch_size=2) == {"revisions": 5, "heads": 1}
    assert store.latest(tmp_path, clinical_identity) == original
    with sqlite3.connect(filename) as db:
        assert hashes == db.execute("SELECT content_hash FROM classification_revisions ORDER BY revision").fetchall()
        assert all("evidence_ref" in row[0] for row in db.execute("SELECT payload_json FROM classification_revisions"))
    assert store.optimize(tmp_path, compact_file=True) == {"revisions": 0, "heads": 0}
    assert store.save(tmp_path, clinical_identity, "signature", value, "5", 5) == original
    assert store.save(tmp_path, clinical_identity, "signature", value, "6", 5)["revision"] == 6


def test_summary_reads_only_compact_indexed_heads_and_never_resolves_evidence(tmp_path, monkeypatch):
    clinical_identity = context()
    store.save(tmp_path, clinical_identity, "signature", assessment(clinical_identity))
    calls = []
    original_connect = sqlite3.connect
    def traced(*args, **kwargs):
        db = original_connect(*args, **kwargs)
        db.set_trace_callback(calls.append)
        return db
    monkeypatch.setattr(store.sqlite3, "connect", traced)
    monkeypatch.setattr(objects, "get_many", lambda *a, **k: pytest.fail("No shared blob access in summaries"))
    result = store.batch_summaries(tmp_path, [clinical_identity])
    assert result[store.variant_key(clinical_identity)][0]["applied_criteria"] == [{"code": "BS1", "strength": "STRONG"}]
    assert not any("classification_revisions" in query or "json_extract" in query for query in calls)
    with original_connect(store.path(tmp_path)) as db:
        plan = db.execute("EXPLAIN QUERY PLAN SELECT identity_json,criteria_json FROM classification_heads WHERE variant_key=?", ("x",)).fetchall()
    assert any("classification_variant" in row[3] for row in plan)


def test_missing_or_corrupted_evidence_never_silently_reconstructs_a_result(tmp_path):
    clinical_identity = context()
    store.save(tmp_path, clinical_identity, "signature", assessment(clinical_identity))
    compact = store.latest(tmp_path, clinical_identity, resolve_evidence=False)
    reference = compact["assessment"]["population_evidence"]["evidence_ref"]
    # Simulate external damage, explicitly bypassing immutability for this test.
    with sqlite3.connect(objects.path()) as db:
        db.execute("DROP TRIGGER evidence_no_update")
        db.execute("UPDATE evidence_objects SET payload=? WHERE object_id=?", (b"damaged", reference))
    with pytest.raises(ValueError): store.latest(tmp_path, clinical_identity)
    assert store.batch_summaries(tmp_path, [clinical_identity])


def test_export_and_restore_retains_audit_without_patient_identifiers(tmp_path, monkeypatch):
    clinical_identity = context()
    original = store.save(tmp_path, clinical_identity, "signature", assessment(clinical_identity))
    portable = tmp_path / "portable.sqlite"
    assert store.export_evidence(tmp_path, portable) == 2
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(portable))
    assert store.latest(tmp_path, clinical_identity) == original
    restored = tmp_path / "restored.sqlite"
    assert objects.restore(portable, restored) == 2
    monkeypatch.setenv("HELPER_ACMG_EVIDENCE_DB", str(restored))
    assert store.latest(tmp_path, clinical_identity) == original


def test_compact_view_marks_unavailable_archive_for_review(tmp_path):
    from helper_next.api.acmg_calculator import _population_needs_review
    clinical_identity = context()
    store.save(tmp_path, clinical_identity, "signature", assessment(clinical_identity))
    compact = store.latest(tmp_path, clinical_identity, resolve_evidence=False)
    assert objects.available(objects.references(compact["assessment"]))
    objects.path().rename(tmp_path / "offline.sqlite")
    assert _population_needs_review(compact, clinical_identity)


def test_cache_is_bounded_and_object_reads_are_private_copies(monkeypatch):
    monkeypatch.setattr(objects, "MAX_CACHE_BYTES", 1024)
    ids = objects.put_many([("population_profile", {"padding": str(index) * 800}) for index in range(5)])
    assert objects._cache_bytes <= 1024
    key = ("population_profile", ids[0])
    value = objects.get_many([key])[key]
    value["padding"] = "changed"
    assert objects.get_many([key])[key]["padding"] != "changed"


def test_concurrent_object_writers_converge_without_replacement():
    def write(_):
        return objects.put_many([("population_profile", profile())])[0]
    with ThreadPoolExecutor(max_workers=4) as pool:
        keys = list(pool.map(write, range(16)))
    assert len(set(keys)) == 1
    with sqlite3.connect(objects.path()) as db:
        assert db.execute("SELECT COUNT(*) FROM evidence_objects").fetchone()[0] == 1


def test_registry_is_parsed_once_across_warm_concurrent_reads_and_refreshes_on_replace(tmp_path, monkeypatch):
    filename = tmp_path / "registry.json"
    filename.write_text(json.dumps({"schema_version": 1, "profiles": [profile()]}))
    monkeypatch.setenv("HELPER_ACMG_POPULATION_RULES", str(filename))
    original_read = Path.read_text
    reads = []
    def counted(self, *args, **kwargs):
        if self == filename: reads.append(self)
        return original_read(self, *args, **kwargs)
    monkeypatch.setattr(Path, "read_text", counted)
    with ThreadPoolExecutor(max_workers=4) as pool:
        values = list(pool.map(lambda _: registry.select(identity()), range(20)))
    assert len(reads) == 1 and all(value["version"] == "test-1" for value in values)
    values[0]["criteria"].clear()
    assert registry.select(identity())["criteria"]
    updated = profile(); updated["version"] = "test-2"
    temporary = tmp_path / "next.json"
    temporary.write_text(json.dumps({"schema_version": 1, "profiles": [updated]}))
    temporary.replace(filename)
    assert registry.select(identity())["version"] == "test-2" and len(reads) == 2


def test_maintenance_command_backs_up_before_migrating_and_exports_a_companion(tmp_path, monkeypatch, capsys):
    import importlib.util
    import sys
    script = Path(__file__).resolve().parents[1] / "scripts/optimize_acmg_storage.py"
    spec = importlib.util.spec_from_file_location("optimize_acmg_storage", script)
    command = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(command)
    clinical_identity = context()
    value = assessment(clinical_identity)
    legacy(tmp_path / "run", clinical_identity, value, revisions=2)
    backup, companion = tmp_path / "backup.sqlite", tmp_path / "companion.sqlite"
    monkeypatch.setattr(sys, "argv", [str(script), "--run-dir", str(tmp_path / "run"), "--backup", str(backup),
                                     "--compact", "--export-evidence", str(companion)])
    command.main()
    result = json.loads(capsys.readouterr().out)
    assert result["revisions"] == 2 and result["exported_objects"] == 2
    with sqlite3.connect(backup) as db:
        saved = json.loads(db.execute("SELECT payload_json FROM classification_revisions LIMIT 1").fetchone()[0])
        assert saved == value and "evidence_ref" not in saved["population_evidence"]
    assert store.latest(tmp_path / "run", clinical_identity)["assessment"] == value
