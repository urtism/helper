"""Immutable public evidence shared across runs; patient identities stay in runs.

Objects are canonical JSON, addressed by SHA256(kind + NUL + JSON), compressed
once and verified on reading. Both this archive and run databases need backup.
"""
from collections import OrderedDict
from contextlib import closing
import copy
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import threading
import zlib

from helper_variants import gnomad_frequency


MAX_OBJECT_BYTES = 4 * 1024 * 1024
MAX_CACHE_BYTES = 16 * 1024 * 1024
MAX_CACHE_OBJECTS = 1024
_cache = OrderedDict()
_cache_bytes = 0
_lock = threading.RLock()
_ALLELE = ("assembly", "chromosome", "position", "reference", "alternate")


def path():
    configured = os.environ.get("HELPER_ACMG_EVIDENCE_DB", "").strip()
    return Path(configured).expanduser() if configured else gnomad_frequency.cache_path().with_name("acmg_evidence.sqlite3")


def _json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _key(kind, raw):
    return hashlib.sha256(kind.encode() + b"\0" + raw).hexdigest()


def _stamp(filename):
    states = []
    for name in (str(filename), str(filename) + "-wal"):
        try:
            stat = os.stat(name)
            states.append((stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns))
        except FileNotFoundError:
            states.append(None)
    return str(filename.resolve()), tuple(states)


def _remember(key, raw):
    global _cache_bytes
    with _lock:
        previous = _cache.pop(key, None)
        if previous is not None:
            _cache_bytes -= len(previous)
        if len(raw) <= MAX_CACHE_BYTES:
            _cache[key] = raw
            _cache_bytes += len(raw)
        while _cache and (_cache_bytes > MAX_CACHE_BYTES or len(_cache) > MAX_CACHE_OBJECTS):
            _, old = _cache.popitem(last=False)
            _cache_bytes -= len(old)


def _initialize(db):
    db.execute("CREATE TABLE IF NOT EXISTS evidence_objects (object_id TEXT PRIMARY KEY,kind TEXT NOT NULL,"
               "raw_bytes INTEGER NOT NULL,payload BLOB NOT NULL) WITHOUT ROWID")
    for operation in ("UPDATE", "DELETE"):
        db.execute("CREATE TRIGGER IF NOT EXISTS evidence_no_" + operation.lower() +
                   " BEFORE " + operation + " ON evidence_objects BEGIN SELECT RAISE(ABORT,'Immutable ACMG evidence'); END")
    db.commit()


def put_many(objects, database=None):
    """Commit shared objects before the run stores references; never replace one."""
    if not objects:
        return []
    prepared = []
    for kind, value in objects:
        if kind not in {"population_profile", "population_source"}:
            raise ValueError("Tipo di evidenza ACMG non supportato")
        raw = _json(value)
        if len(raw) > MAX_OBJECT_BYTES:
            raise ValueError("Oggetto di evidenza ACMG troppo grande")
        prepared.append((_key(kind, raw), kind, raw))
    filename = Path(database or path()).resolve()
    filename.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(filename, timeout=30)) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE name='evidence_objects' AND type='table'").fetchone():
            # WAL activation can raise SQLITE_BUSY immediately despite the busy
            # timeout when first writers race. Serialize schema setup across
            # threads/processes, then recheck after acquiring the lock.
            with filename.with_suffix(filename.suffix + ".init.lock").open("a+b") as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                try:
                    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='evidence_objects' AND type='table'").fetchone():
                        db.execute("PRAGMA journal_mode=WAL")
                        _initialize(db)
                finally:
                    fcntl.flock(lock, fcntl.LOCK_UN)
        ids = list({item[0] for item in prepared})
        existing = set()
        for offset in range(0, len(ids), 400):
            batch = ids[offset:offset + 400]
            existing.update(row[0] for row in db.execute("SELECT object_id FROM evidence_objects WHERE object_id IN ("
                            + ",".join("?" for _ in batch) + ")", batch))
        with db:
            for object_id, kind, raw in prepared:
                if object_id not in existing:
                    db.execute("INSERT OR IGNORE INTO evidence_objects VALUES (?,?,?,?)",
                               (object_id, kind, len(raw), zlib.compress(raw)))
                    existing.add(object_id)
    # Return only durable references. Orphan public objects after a failed run
    # save are harmless; deleting objects is never part of normal cache cleanup.
    stamp = _stamp(filename)
    for object_id, kind, raw in prepared:
        _remember((stamp, kind, object_id), raw)
    return [item[0] for item in prepared]


def get_many(references, database=None):
    """One indexed batch for cold objects; bounded verified cache for warm reads."""
    references = list(dict.fromkeys(references))
    if not references:
        return {}
    filename = Path(database or path()).resolve()
    if not filename.is_file():
        raise ValueError("Archivio delle evidenze ACMG non disponibile: ripristinare il backup condiviso")
    stamp = _stamp(filename)
    raw_values, missing = {}, []
    with _lock:
        for kind, object_id in references:
            if (not isinstance(object_id, str) or len(object_id) != 64
                    or any(char not in "0123456789abcdef" for char in object_id)):
                raise ValueError("Riferimento di evidenza ACMG non valido")
            key = (stamp, kind, object_id)
            if key in _cache:
                raw_values[(kind, object_id)] = _cache[key]
                _cache.move_to_end(key)
            else:
                missing.append((kind, object_id))
    if missing:
        with closing(sqlite3.connect(filename.as_uri() + "?mode=ro", uri=True)) as db:
            for offset in range(0, len(missing), 400):
                batch = missing[offset:offset + 400]
                rows = db.execute("SELECT object_id,kind,raw_bytes,payload FROM evidence_objects WHERE object_id IN ("
                                  + ",".join("?" for _ in batch) + ")", [item[1] for item in batch])
                for object_id, kind, length, payload in rows:
                    if not 0 <= length <= MAX_OBJECT_BYTES:
                        raise ValueError("Dimensione dell'evidenza ACMG non valida")
                    decoder = zlib.decompressobj()
                    try:
                        raw = decoder.decompress(payload, MAX_OBJECT_BYTES + 1)
                    except zlib.error as exc:
                        raise ValueError("Evidenza ACMG danneggiata") from exc
                    if (not decoder.eof or decoder.unused_data or len(raw) != length
                            or _key(kind, raw) != object_id):
                        raise ValueError("Integrità dell'evidenza ACMG non verificata")
                    raw_values[(kind, object_id)] = raw
                    _remember((stamp, kind, object_id), raw)
    if any(item not in raw_values for item in references):
        raise ValueError("Evidenza ACMG mancante: ripristinare gli oggetti condivisi")
    return {item: json.loads(raw_values[item]) for item in references}


def compact(assessment):
    """Extract only explicitly public source fields, never sample/context data."""
    population = assessment.get("population_evidence")
    if not population or "evidence" not in population:
        return assessment
    source = {key: population.get(key) for key in ("dataset", "release", "source_url", "guidance_url", "evidence")}
    for key in ("historical_sources", "source_summary"):
        if key in population:
            source[key] = population[key]
    source["allele"] = {key: population["identity"].get(key) for key in _ALLELE}
    objects = [("population_source", source)]
    if population.get("profile") is not None:
        objects.append(("population_profile", population["profile"]))
    references = put_many(objects)
    result = copy.deepcopy(assessment)
    saved = result["population_evidence"]
    saved.pop("evidence")
    saved.pop("historical_sources", None)
    saved.pop("source_summary", None)
    saved["evidence_ref"] = references[0]
    if len(references) > 1:
        saved.pop("profile")
        saved["profile_ref"] = references[1]
    return result


def references(assessment):
    population = assessment.get("population_evidence") or {}
    return [(kind, population[key]) for kind, key in (
        ("population_source", "evidence_ref"), ("population_profile", "profile_ref")) if key in population]


def available(references):
    """Check compact-view references using only indexed metadata, without blobs."""
    requested = set(references)
    if not requested:
        return True
    filename = path().resolve()
    if not filename.is_file():
        return False
    with closing(sqlite3.connect(filename.as_uri() + "?mode=ro", uri=True)) as db:
        found = set()
        values = list(requested)
        for offset in range(0, len(values), 400):
            batch = values[offset:offset + 400]
            found.update((kind, object_id) for object_id, kind in db.execute(
                "SELECT object_id,kind FROM evidence_objects WHERE object_id IN ("
                + ",".join("?" for _ in batch) + ")", [value[1] for value in batch]))
    return requested <= found


def restore(source, destination=None):
    """Merge a portable companion into the shared archive, verifying every object."""
    filename = Path(source).resolve()
    if not filename.is_file():
        raise ValueError("Archivio di ripristino delle evidenze non disponibile")
    count = 0
    with closing(sqlite3.connect(filename.as_uri() + "?mode=ro", uri=True)) as db:
        cursor = db.execute("SELECT kind,object_id FROM evidence_objects")
        while True:
            rows = cursor.fetchmany(200)
            if not rows:
                break
            values = get_many(rows, database=filename)
            put_many([(kind, value) for (kind, _), value in values.items()], database=destination)
            count += len(rows)
    return count


def expand(assessment):
    requested = references(assessment)
    if not requested:
        return assessment  # Legacy inline snapshots remain readable without migration.
    objects = get_many(requested)
    result = copy.deepcopy(assessment)
    population = result["population_evidence"]
    source = objects[("population_source", population.pop("evidence_ref"))]
    if (source["allele"] != {key: population["identity"].get(key) for key in _ALLELE}
            or any(source[key] != population.get(key) for key in ("dataset", "release", "source_url", "guidance_url"))):
        raise ValueError("L'evidenza condivisa non corrisponde all'allele della classificazione")
    population["evidence"] = source["evidence"]
    for key in ("historical_sources", "source_summary"):
        if key in source:
            population[key] = source[key]
    if "profile_ref" in population:
        population["profile"] = objects[("population_profile", population.pop("profile_ref"))]
    return result
