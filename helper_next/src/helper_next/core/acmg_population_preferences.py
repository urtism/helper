"""Shared, versioned gene/phenotype/inheritance threshold preferences.

Reads never create files. Only explicit edits write; patient/run/allele identifiers
are not stored. Heads are indexed and history is retained for reset and audit.
"""
from contextlib import closing
import copy
from datetime import datetime, timezone
from functools import lru_cache
import json
import os
from pathlib import Path
import sqlite3

from helper_next.core.acmg_digest import digest
from helper_next.core import acmg_evidence_store


class PreferenceConflict(ValueError):
    pass


def path():
    configured = os.environ.get("HELPER_ACMG_POPULATION_PREFERENCES_DB", "").strip()
    return Path(configured).expanduser() if configured else acmg_evidence_store.path().with_name("acmg_population_thresholds.sqlite3")


def context_key(identity):
    return digest([identity["gene"], identity["disease"], identity["inheritance"]])["value"]


def revision():
    filename = path().resolve()
    states = []
    for name in (str(filename), str(filename) + "-wal"):
        try:
            stat = os.stat(name)
            states.append((stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
        except FileNotFoundError:
            states.append(None)
    return str(filename), tuple(states)


@lru_cache(maxsize=512)
def _latest(stamp, key):
    if stamp[1][0] is None:
        return None
    with closing(sqlite3.connect(Path(stamp[0]).as_uri() + "?mode=ro", uri=True)) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='population_threshold_heads'").fetchone():
            return None  # A concurrent first writer may not have committed its schema yet.
        row = db.execute("SELECT revision,profile_json,saved_at FROM population_threshold_heads WHERE context_key=?", (key,)).fetchone()
    return dict(revision=row[0], profile=json.loads(row[1]) if row[1] else None, saved_at=row[2]) if row else None


def latest(identity):
    return copy.deepcopy(_latest(revision(), context_key(identity)))


def save(identity, profile, expected_revision):
    from helper_next.core.acmg_population_rules import validate
    if type(expected_revision) is not int or expected_revision < 0:
        raise ValueError("Revisione delle soglie non valida")
    if profile is not None:
        profile = validate(profile)
        if (profile["gene"], profile["disease"], [profile["inheritance"]]) != (
                identity["gene"], identity["disease"], identity["inheritance"]):
            raise ValueError("Le soglie non corrispondono al contesto selezionato")
    filename = path().resolve()
    filename.parent.mkdir(parents=True, exist_ok=True)
    key = context_key(identity)
    with closing(sqlite3.connect(filename, timeout=30)) as db:
        db.execute("BEGIN IMMEDIATE")
        db.execute("CREATE TABLE IF NOT EXISTS population_threshold_heads (context_key TEXT PRIMARY KEY, revision INTEGER NOT NULL, profile_json TEXT, saved_at TEXT NOT NULL)")
        db.execute("CREATE TABLE IF NOT EXISTS population_threshold_history (context_key TEXT NOT NULL, revision INTEGER NOT NULL, profile_json TEXT, saved_at TEXT NOT NULL, PRIMARY KEY(context_key,revision)) WITHOUT ROWID")
        row = db.execute("SELECT revision FROM population_threshold_heads WHERE context_key=?", (key,)).fetchone()
        current = row[0] if row else 0
        if expected_revision != current:
            raise PreferenceConflict("Soglie modificate in un'altra scheda: ricarica prima di salvare")
        next_revision = current + 1
        if profile is not None:
            profile["version"] = "local-" + str(next_revision)
        raw = json.dumps(profile, ensure_ascii=False, sort_keys=True, allow_nan=False) if profile is not None else None
        now = datetime.now(timezone.utc).isoformat()
        db.execute("INSERT INTO population_threshold_history VALUES (?,?,?,?)", (key, next_revision, raw, now))
        db.execute("INSERT INTO population_threshold_heads VALUES (?,?,?,?) ON CONFLICT(context_key) DO UPDATE SET revision=excluded.revision,profile_json=excluded.profile_json,saved_at=excluded.saved_at", (key, next_revision, raw, now))
        db.commit()
    return dict(revision=next_revision, profile=profile, saved_at=now)
