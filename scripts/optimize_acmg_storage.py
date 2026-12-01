"""Migrate a run's ACMG storage, or export its portable public-evidence companion."""
import argparse
import json
from pathlib import Path
import sqlite3

from helper_next.core import acmg_classification_store as store
from helper_next.core import acmg_evidence_store as evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--evidence-db", type=Path, help="Shared immutable evidence archive")
    parser.add_argument("--backup", type=Path, help="Create a SQLite backup before migration (must not already exist)")
    parser.add_argument("--compact", action="store_true", help="Reclaim free run-database pages with VACUUM after migration")
    parser.add_argument("--export-evidence", type=Path, help="Export all referenced public objects to a portable SQLite companion")
    parser.add_argument("--restore-evidence", type=Path, help="Merge a portable evidence companion into the shared archive")
    args = parser.parse_args()
    if args.evidence_db:
        import os
        os.environ["HELPER_ACMG_EVIDENCE_DB"] = str(args.evidence_db)
    filename = store.path(args.run_dir)
    if not filename.is_file():
        parser.error("Run interpretation database does not exist")
    if args.backup:
        args.backup.parent.mkdir(parents=True, exist_ok=True)
        with args.backup.open("xb"):
            pass
        with sqlite3.connect(filename.resolve().as_uri() + "?mode=ro", uri=True) as source, sqlite3.connect(args.backup) as target:
            source.backup(target)
    before = filename.stat().st_size
    restored = evidence.restore(args.restore_evidence) if args.restore_evidence else 0
    result = store.optimize(args.run_dir, compact_file=args.compact)
    if args.restore_evidence:
        result["restored_objects"] = restored
    if args.export_evidence:
        result["exported_objects"] = store.export_evidence(args.run_dir, args.export_evidence)
    result.update(run_bytes_before=before, run_bytes_after=filename.stat().st_size, shared_archive=str(evidence.path()))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
