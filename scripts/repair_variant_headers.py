"""Preview/apply verified legacy VCF header recovery and offline ACMG recalculation.

PYTHONPATH=helper_next/src python scripts/repair_variant_headers.py --index /path/variants.sqlite --report /tmp/header-repair
Add --apply --recalculate to back up the databases, recover headers, recalculate
automatic ACMG and rebuild the existing default sample tables offline.
"""
import argparse
from datetime import datetime, timezone
import fcntl
import json
from pathlib import Path
import sqlite3

from helper_variants import annotation_headers, store


def backup(source, target):
    if source.is_file():
        with sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True) as original, sqlite3.connect(target) as copied:
            original.backup(copied)


def recalculate(database, output, record):
    from helper_next.core import acmg_automatic_store
    from helper_next.api.variants import prepare_run_sample_tables
    from helper_next.core.acmg_evaluation import prepare_automatic_classification
    from helper_variants import run_evidence
    state = run_evidence._read(database)
    state.update(status="running", phase="ACMG", updated_at=datetime.now(timezone.utc).isoformat())
    progress = {}
    state["acmg_preparation"] = progress
    entry = dict(database=database, record=record)
    previous = None
    def checkpoint():
        nonlocal previous
        run_evidence._save(database, state)
        (output / "progress.json").write_text(json.dumps(state, indent=2))
        current = (state["phase"], progress.get("attempted", 0) // 100, progress.get("status"))
        if current != previous:
            print(json.dumps(dict(phase=state["phase"], attempted=progress.get("attempted"),
                                  total=progress.get("total"), status=progress.get("status"))), flush=True)
            previous = current
    acmg_automatic_store.prepare_run(database, record,
        lambda payload: prepare_automatic_classification(payload, entry), progress, checkpoint, lambda: False)
    prepare_run_sample_tables(database, record, state, checkpoint, lambda: False)
    state.update(status="partial" if progress.get("errors") else "complete", signature=run_evidence._signature(database),
                 finished_at=datetime.now(timezone.utc).isoformat())
    checkpoint()
    return state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--recalculate", action="store_true")
    args = parser.parse_args()
    if args.recalculate and not args.apply:
        parser.error("--recalculate requires --apply")
    # Clinical reconstruction is explicitly offline; existing source adapters
    # and durable signatures still validate every input and preserve user saves.
    import os
    os.environ["HELPER_TRANSCRIPT_FETCH"] = "0"
    os.environ["HELPER_GNOMAD_OFFLINE"] = "1"
    database = args.index.resolve()
    output = args.report.resolve()
    output.mkdir(parents=True, exist_ok=True)
    with store.connect(database) as db:
        runs = db.execute("SELECT run_key,source_path,metadata_json FROM runs").fetchall()
        if len(runs) != 1:
            raise ValueError("Recovery command requires one physical run")
        run = dict(runs[0])
    metadata = json.loads(run["metadata_json"])
    record = {**metadata, "id": metadata.get("history_id") or run["run_key"], "run_dir": run["source_path"],
              "run_id": metadata.get("run_id") or Path(run["source_path"]).name}
    preview = annotation_headers.recover(database, run_dir=record["run_dir"])
    (output / "preview.json").write_text(json.dumps(preview, indent=2))
    if args.apply:
        if (output / "variants-before.sqlite").exists():
            raise ValueError("Choose a new report directory; existing backups are never overwritten")
        from helper_variants import run_evidence
        with run_evidence._lock_path(database).open("a+b") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            backup(database, output / "variants-before.sqlite")
            backup(Path(record["run_dir"]) / "results/INTERPRETATIONS/interpretations.sqlite", output / "interpretations-before.sqlite")
            result = annotation_headers.recover(database, run_dir=record["run_dir"], apply=True)
            (output / "recovery.json").write_text(json.dumps(result, indent=2))
            if args.recalculate:
                result["acmg"] = recalculate(database, output, record)
    else:
        result = preview
    (output / "result.json").write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
