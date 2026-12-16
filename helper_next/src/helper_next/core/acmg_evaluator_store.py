"""Reusable automatic evaluations, independent of worksheet revisions."""
from contextlib import closing, contextmanager
import json
import logging
import sqlite3
import zlib

from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_pvs1_store import path


_LOG = logging.getLogger(__name__)


class EvaluatorResults:
    def __init__(self, run_dir, identities):
        self.filename = path(run_dir).resolve()
        self.rows = {}
        self.pending = {}
        keys = tuple(dict.fromkeys(digest(identity)["value"] for identity in identities))
        if not keys or not self.filename.is_file():
            return
        try:
            with closing(sqlite3.connect(self.filename.as_uri() + "?mode=ro", uri=True)) as db:
                exists = db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='evaluator_results'").fetchone()
                if exists:
                    for start in range(0, len(keys), 400):
                        batch = keys[start:start + 400]
                        placeholders = ",".join("?" for _ in batch)
                        rows = db.execute("SELECT identity_key,evaluator,signature,payload FROM evaluator_results "
                                          f"WHERE identity_key IN ({placeholders})", batch)
                        self.rows.update(((identity, evaluator), (signature, payload))
                                         for identity, evaluator, signature, payload in rows)
        except sqlite3.Error:
            _LOG.warning("Could not read stored ACMG evaluator results", exc_info=True)

    def evaluate(self, codes, identity, signature, calculate, *, valid=None, cacheable=None):
        key = (digest(identity)["value"], ",".join(codes))
        stored = self.rows.get(key)
        if stored and stored[0] == signature:
            try:
                result = json.loads(zlib.decompress(stored[1]))
                if valid is None or valid(result):
                    return result
            except (KeyError, ValueError, zlib.error):
                _LOG.warning("Could not decode stored ACMG evaluator result", exc_info=True)
        result = calculate()
        if cacheable is None or cacheable(result):
            payload = zlib.compress(json.dumps(result, ensure_ascii=False, allow_nan=False).encode(), level=1)
            self.rows[key] = (signature, payload)
            previous = stored[0] if stored else None
            if key in self.pending:
                previous = self.pending[key][2]
            self.pending[key] = (signature, payload, previous)
        return result

    def flush(self):
        if not self.pending:
            return
        try:
            self.filename.parent.mkdir(parents=True, exist_ok=True)
            with closing(sqlite3.connect(self.filename, timeout=30)) as db, db:
                db.execute("CREATE TABLE IF NOT EXISTS evaluator_results (identity_key TEXT NOT NULL, "
                           "evaluator TEXT NOT NULL, signature TEXT NOT NULL, payload BLOB NOT NULL, "
                           "PRIMARY KEY(identity_key,evaluator)) WITHOUT ROWID")
                db.executemany("INSERT INTO evaluator_results VALUES (?,?,?,?) "
                               "ON CONFLICT(identity_key,evaluator) DO UPDATE SET "
                               "signature=excluded.signature,payload=excluded.payload "
                               "WHERE evaluator_results.signature = ?",
                               [(*key, *row) for key, row in self.pending.items()])
        except (OSError, sqlite3.Error):
            _LOG.warning("Could not store ACMG evaluator results", exc_info=True)


@contextmanager
def evaluator_results(run_dir, identities):
    results = EvaluatorResults(run_dir, identities)
    yield results
    results.flush()
