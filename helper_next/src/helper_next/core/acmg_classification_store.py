"""Indexed classification heads and append-only revisions in the run database."""
import json
import sqlite3
from datetime import datetime, timezone

from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_pvs1_store import path, MAX_SNAPSHOT_BYTES
from helper_next.core import acmg_evidence_store as evidence_store


def variant_key(identity):
    return digest({key: identity[key] for key in ("sample", "assembly", "chromosome", "position", "reference", "alternate")})["value"]


def _decode(row, resolve_evidence=True):
    if row is None:
        return None
    value = dict(row)
    value["identity"] = json.loads(value.pop("identity_json"))
    if "payload_json" in value:
        value["assessment"] = json.loads(value.pop("payload_json"))
        if resolve_evidence:
            value["assessment"] = evidence_store.expand(value["assessment"])
    value.pop("identity_key", None)
    value.pop("content_hash", None)
    return value


def _exists(db):
    return bool(db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='classification_heads'").fetchone())


def latest(run_dir, identity, *, resolve_evidence=True):
    database = path(run_dir)
    if not database.is_file():
        return None
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        db.row_factory = sqlite3.Row
        if not _exists(db):
            return None
        return _decode(db.execute("SELECT r.* FROM classification_heads h JOIN classification_revisions r "
                                  "ON r.identity_key=h.identity_key AND r.revision=h.revision WHERE h.identity_key=?",
                                  (digest(identity)["value"],)).fetchone(), resolve_evidence)


def _initialize(db):
    db.executescript("CREATE TABLE IF NOT EXISTS classification_revisions ("
                     "identity_key TEXT NOT NULL,revision INTEGER NOT NULL,identity_json TEXT NOT NULL,"
                     "signature TEXT NOT NULL,payload_json TEXT NOT NULL,note TEXT NOT NULL,saved_at TEXT NOT NULL,"
                     "content_hash TEXT NOT NULL,PRIMARY KEY(identity_key,revision));"
                     "CREATE TABLE IF NOT EXISTS classification_heads (identity_key TEXT PRIMARY KEY,variant_key TEXT NOT NULL,"
                     "revision INTEGER NOT NULL,classification TEXT NOT NULL,points INTEGER NOT NULL,requires_review INTEGER NOT NULL,"
                     "saved_at TEXT NOT NULL,identity_json TEXT,criteria_json TEXT);"
                     "CREATE INDEX IF NOT EXISTS classification_variant ON classification_heads(variant_key);")
    columns = {row[1] for row in db.execute("PRAGMA table_info(classification_heads)")}
    if not {"identity_json", "criteria_json"} <= columns:
        db.execute("BEGIN IMMEDIATE")
        columns = {row[1] for row in db.execute("PRAGMA table_info(classification_heads)")}
        for column in ("identity_json", "criteria_json"):
            if column not in columns:
                db.execute("ALTER TABLE classification_heads ADD COLUMN " + column + " TEXT")
        db.commit()


def summaries(run_dir, identity):
    return batch_summaries(run_dir, [identity]).get(variant_key(identity), [])


def batch_summaries(run_dir, identities):
    """Read current heads and compact applied criteria in bounded indexed batches."""
    database = path(run_dir)
    if not database.is_file():
        return {}
    keys = list(dict.fromkeys(variant_key(identity) for identity in identities))
    result = {}
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        db.row_factory = sqlite3.Row
        if not _exists(db):
            return {}
        compact_heads = {"identity_json", "criteria_json"} <= {row[1] for row in db.execute("PRAGMA table_info(classification_heads)")}
        for start in range(0, len(keys), 400):
            batch = keys[start:start + 400]
            placeholders = ",".join("?" for _ in batch)
            legacy = ("SELECT h.variant_key,r.identity_json,h.revision,h.classification,h.points,h.requires_review,h.saved_at, "
                      "json_extract(r.payload_json,'$.criteria') AS criteria_json "
                      "FROM classification_heads h JOIN classification_revisions r "
                      "ON r.identity_key=h.identity_key AND r.revision=h.revision "
                      f"WHERE h.variant_key IN ({placeholders})")
            if compact_heads:
                heads = db.execute("SELECT variant_key,identity_json,revision,classification,points,requires_review,saved_at,criteria_json "
                                   f"FROM classification_heads WHERE variant_key IN ({placeholders})", batch).fetchall()
                rows = [row for row in heads if row["identity_json"] is not None and row["criteria_json"] is not None]
                # Only pre-migration heads need the legacy JSON path. No mutation on read.
                if len(rows) != len(heads):
                    rows += db.execute(legacy + " AND (h.identity_json IS NULL OR h.criteria_json IS NULL)", batch).fetchall()
            else:
                rows = db.execute(legacy, batch).fetchall()
            for row in rows:
                record = _decode(row)
                record["applied_criteria"] = [
                    {"code": criterion["code"], "strength": criterion["strength"]}
                    for criterion in json.loads(record.pop("criteria_json") or "[]")]
                result.setdefault(record.pop("variant_key"), []).append(record)
    return result


def save(run_dir, identity, signature, assessment, note="", expected_revision=0, *, resolve_evidence=True):
    if not isinstance(note, str) or len(note) > 1000 or type(expected_revision) is not int or expected_revision < 0:
        raise ValueError("Nota o revisione della classificazione non valida")
    key = digest(identity)["value"]
    content = digest([signature, assessment, note.strip()])["value"]
    database = path(run_dir)
    if assessment.get("population_evidence") and database.resolve() == evidence_store.path().resolve():
        raise ValueError("L'archivio condiviso delle evidenze deve essere distinto dal database della run")
    database.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(database, timeout=5) as db:
        db.row_factory = sqlite3.Row
        _initialize(db)
        db.execute("BEGIN IMMEDIATE")
        previous = db.execute("SELECT r.* FROM classification_heads h JOIN classification_revisions r "
                              "ON r.identity_key=h.identity_key AND r.revision=h.revision WHERE h.identity_key=?", (key,)).fetchone()
        if previous and previous["content_hash"] == content:
            return _decode(previous, resolve_evidence)
        if (previous["revision"] if previous else 0) != expected_revision:
            raise ValueError("Classificazione aggiornata da un'altra scheda: riaprila prima di salvare")
        revision = (previous["revision"] if previous else 0) + 1
        compact = evidence_store.compact(assessment)
        payload = json.dumps(compact, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
        if len(payload.encode()) > MAX_SNAPSHOT_BYTES:
            raise ValueError("Classificazione troppo grande")
        now = datetime.now(timezone.utc).isoformat()
        identity_json = json.dumps(identity, sort_keys=True)
        criteria_json = json.dumps([{key: row[key] for key in ("code", "strength")} for row in assessment["criteria"]], separators=(",", ":"))
        db.execute("INSERT INTO classification_revisions VALUES (?,?,?,?,?,?,?,?)", (
            key, revision, identity_json, signature, payload, note.strip(), now, content))
        db.execute("INSERT INTO classification_heads (identity_key,variant_key,revision,classification,points,requires_review,saved_at,identity_json,criteria_json) "
                   "VALUES (?,?,?,?,?,?,?,?,?) ON CONFLICT(identity_key) DO UPDATE SET "
                   "revision=excluded.revision,classification=excluded.classification,points=excluded.points,"
                   "requires_review=excluded.requires_review,saved_at=excluded.saved_at,identity_json=excluded.identity_json,criteria_json=excluded.criteria_json", (
                       key, variant_key(identity), revision, assessment["classification"], assessment["total_points"], int(assessment["requires_review"]), now,
                       identity_json, criteria_json))
        return _decode(db.execute("SELECT * FROM classification_revisions WHERE identity_key=? AND revision=?", (key, revision)).fetchone(), resolve_evidence)


def optimize(run_dir, *, batch_size=200, compact_file=False):
    """Bounded, restartable representation migration; clinical revisions stay identical."""
    database = path(run_dir)
    if not database.is_file():
        return dict(revisions=0, heads=0)
    if database.resolve() == evidence_store.path().resolve():
        raise ValueError("L'archivio condiviso delle evidenze deve essere distinto dal database della run")
    revisions = heads = 0
    with sqlite3.connect(database, timeout=30) as db:
        db.row_factory = sqlite3.Row
        if not _exists(db):
            return dict(revisions=0, heads=0)
        _initialize(db)
        end = db.execute("SELECT COALESCE(MAX(rowid),0) FROM classification_revisions").fetchone()[0]
        after = 0
        while True:
            rows = db.execute("SELECT rowid,* FROM classification_revisions WHERE rowid>? AND rowid<=? ORDER BY rowid LIMIT ?",
                              (after, end, max(1, min(int(batch_size), 1000)))).fetchall()
            if not rows:
                break
            with db:
                for row in rows:
                    assessment = json.loads(row["payload_json"])
                    converted = evidence_store.compact(assessment)
                    if converted is not assessment:
                        payload = json.dumps(converted, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)
                        db.execute("UPDATE classification_revisions SET payload_json=? WHERE identity_key=? AND revision=?",
                                   (payload, row["identity_key"], row["revision"]))
                        revisions += 1
                    cursor = db.execute("UPDATE classification_heads SET identity_json=?,criteria_json=? "
                                        "WHERE identity_key=? AND revision=? AND (identity_json IS NULL OR criteria_json IS NULL)",
                                        (row["identity_json"], json.dumps([{key: item[key] for key in ("code", "strength")}
                                         for item in assessment["criteria"]], separators=(",", ":")), row["identity_key"], row["revision"]))
                    heads += cursor.rowcount
            after = rows[-1]["rowid"]
        if compact_file:
            db.execute("VACUUM")
    return dict(revisions=revisions, heads=heads)


def export_evidence(run_dir, destination):
    """Create a portable evidence companion for a run, without patient metadata."""
    database = path(run_dir)
    count = 0
    if not database.is_file():
        return count
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        if not _exists(db):
            return count
        cursor = db.execute("SELECT payload_json FROM classification_revisions")
        seen = set()
        while True:
            rows = cursor.fetchmany(200)
            if not rows:
                break
            requested = set(reference for row in rows for reference in evidence_store.references(json.loads(row[0]))) - seen
            objects = evidence_store.get_many(requested)
            evidence_store.put_many([(kind, value) for (kind, _), value in objects.items()], database=destination)
            seen.update(requested)
            count += len(requested)
    return count
