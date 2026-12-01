"""Verified header recovery preserves indexed biology and reopens stale jobs."""
import json

import pytest

from helper_variants import annotation_headers as recovery, indexer, store, run_evidence
from helper_next.core import acmg_automatic_store, acmg_work_queue
from helper_next.core.acmg_molecular_impact import annotation_release
from test_variant_indexer import write_vcf, record


@pytest.fixture
def historical(tmp_path):
    source = write_vcf(tmp_path / "results/ANNOTATION/S1.annotated.vcf",
        "1\t10\t.\tA\tG\t40\tPASS\tANN=G|splice_acceptor_variant|HIGH|GENE1|G1|transcript|ENST00000000001.1|protein_coding|1/2|c.1-2A>G|\tGT\t0/1\n")
    source.write_text(source.read_text().replace("##fileformat=VCFv4.2\n",
        '##fileformat=VCFv4.2\n##VEP="v116.0" ensembl=116.example\n'))
    selected = record(tmp_path)
    database = indexer.index_run(selected)["database"]
    with store.connect(database) as db:
        resources = json.loads(db.execute("SELECT resources_json FROM annotation_releases").fetchone()[0])
        for key in recovery.FIELDS:
            resources.pop(key)
        resources["custom_provenance"] = "retain this"
        db.execute("UPDATE annotation_releases SET resources_json=?", (json.dumps(resources),))
    return database, source, selected


def facts(database):
    with store.connect(database) as db:
        return {table: [tuple(row) for row in db.execute("SELECT * FROM " + table + " ORDER BY id")]
                for table in ("variants", "calls", "annotations", "samples", "analyses", "index_sources")}


def resources(database):
    with store.connect(database) as db:
        return json.loads(db.execute("SELECT resources_json FROM annotation_releases ORDER BY id LIMIT 1").fetchone()[0])


def test_preview_and_apply_preserve_biology_and_existing_provenance(historical):
    database, _, selected = historical
    old_facts, old_resources = facts(database), resources(database)
    preview = recovery.recover(database, run_dir=selected["run_dir"])
    assert preview["pending"] == 1 and preview["updated"] == 0
    assert resources(database) == old_resources
    applied = recovery.recover(database, run_dir=selected["run_dir"], apply=True)
    assert applied["updated"] == 1 and not applied["unavailable"]
    after = resources(database)
    assert all(after[k] == v for k, v in old_resources.items())
    assert facts(database) == old_facts
    assert annotation_release({"release_resources": after})[0] == "116"
    assert recovery.recover(database, apply=True)["updated"] == 0


def test_recovery_reopens_all_jobs_for_affected_release_and_changes_input_digest(historical):
    database, _, _ = historical
    with store.connect(database) as db:
        variant_id = db.execute("SELECT id FROM variants LIMIT 1").fetchone()[0]
    before = acmg_automatic_store.input_revisions(database, [variant_id])
    with acmg_work_queue.connect(database) as queue:
        queue.initialize("same-biological-sources")
        queue.build(lambda: False)
        queue.synchronize(lambda: False)
        rows = queue.next_batch()
        queue.acknowledge([(row, 0) for row in rows])
        assert not queue.next_batch()
    recovery.recover(database, apply=True)
    after = acmg_automatic_store.input_revisions(database, [variant_id])
    assert after != before
    with acmg_work_queue.connect(database) as queue:
        queue.synchronize(lambda: False)
        assert queue.next_batch()[0]["variant_id"] == variant_id


def test_reindexing_completed_source_also_recovers_missing_headers(historical):
    database, _, selected = historical
    before = facts(database)
    result = indexer.index_run(selected)
    assert result["sources"][0]["skipped"] is True
    assert annotation_release({"release_resources": resources(database)})[0] == "116"
    assert facts(database) == before


def test_current_indices_do_not_read_or_hash_source_files(historical, monkeypatch):
    database, _, _ = historical
    recovery.recover(database, apply=True)
    monkeypatch.setattr(indexer, "sha256_file", lambda *a: pytest.fail("Already recovered source must not be rescanned"))
    assert recovery.recover(database, apply=True)["updated"] == 0


def test_changed_original_is_rejected_without_mutation(historical):
    database, source, _ = historical
    before = resources(database)
    source.write_text(source.read_text().replace("116", "115"))
    with pytest.raises(indexer.SourceChangedError, match="changed"):
        recovery.recover(database, apply=True)
    assert resources(database) == before


def test_missing_original_remains_explicitly_unresolved(historical):
    database, source, _ = historical
    source.unlink()
    before = resources(database)
    result = recovery.recover(database, apply=True)
    assert result["updated"] == 0 and result["unavailable"][0]["reason"] == "Original VCF unavailable"
    assert resources(database) == before


@pytest.mark.parametrize("change", [
    {"source_sha256": "wrong"}, {"info_tags": ["CSQ"]}, {"header_metadata": ["##VEP=v115"]},
])
def test_conflicting_provenance_is_never_overwritten(historical, change):
    database, _, _ = historical
    old = resources(database) | change
    with store.connect(database) as db:
        db.execute("UPDATE annotation_releases SET resources_json=?", (json.dumps(old),))
    with pytest.raises(ValueError):
        recovery.recover(database, apply=True)
    assert resources(database) == old


def test_priority_action_recovers_before_signature_and_enqueue(historical, monkeypatch):
    database, _, selected = historical
    captured = []
    monkeypatch.setattr(run_evidence, "_signature", lambda db: {"maximum_variant_id": 1,
        "recovered_release": annotation_release({"release_resources": resources(db)})[0]})
    try:
        result = run_evidence.schedule(database, selected, lambda *args: captured.append(args))
        assert result["signature"]["recovered_release"] == "116" and captured
    finally:
        from pathlib import Path
        run_evidence._release(Path(database).resolve())


def test_all_sources_are_verified_before_any_metadata_is_updated(historical):
    database, _, selected = historical
    from pathlib import Path
    root = Path(selected["run_dir"])
    second = write_vcf(root / "results/ANNOTATION/S2.annotated.vcf",
        "1\t20\t.\tC\tT\t40\tPASS\t.\tGT\t0/1\n", samples=("S2",))
    indexer.index_run(selected)
    with store.connect(database) as db:
        for row in db.execute("SELECT id,resources_json FROM annotation_releases").fetchall():
            data = json.loads(row["resources_json"])
            for key in recovery.FIELDS:
                data.pop(key)
            db.execute("UPDATE annotation_releases SET resources_json=? WHERE id=?", (json.dumps(data), row["id"]))
        before = [tuple(row) for row in db.execute("SELECT id,resources_json FROM annotation_releases ORDER BY id")]
    second.write_text(second.read_text() + "\n")
    with pytest.raises(indexer.SourceChangedError):
        recovery.recover(database, apply=True)
    with store.connect(database) as db:
        assert [tuple(row) for row in db.execute("SELECT id,resources_json FROM annotation_releases ORDER BY id")] == before
