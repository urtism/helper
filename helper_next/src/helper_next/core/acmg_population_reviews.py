"""Shared allele/context founder reviews; indexed, cached, explicit writes only.

Use the threshold database/revision token, with separate append-only history.
No network, patient identifiers, gene scans, or molecular cache invalidation.
"""
from contextlib import closing
import copy
from datetime import datetime, timezone
from functools import lru_cache
import json
from pathlib import Path
import sqlite3

from helper_next.core import acmg_population_preferences as preferences
from helper_next.core.acmg_digest import digest


def required(profile):
    return any(rule.get("requires_founder_exclusion") or rule.get("requires_source_review")
               for rule in (profile or {}).get("criteria", {}).values())


def description(profile):
    if any(rule.get("requires_source_review") for rule in profile.get("criteria", {}).values()):
        return dict(kind="SOURCE_CONDITIONS", title="Verifica delle condizioni della specifica VCEP",
            description=profile.get("parameters", {}).get("required_review", "Verificare eccezioni alleliche e condizioni nella fonte prima di applicare i criteri indicati."),
            choices=[["UNKNOWN", "Da verificare"], ["CLEARED", "Condizioni verificate: criterio applicabile"],
                     ["EXCEPTION", "Eccezione o condizione non soddisfatta"]])
    return dict(kind="FOUNDER", title="Verifica delle varianti patogenetiche fondatrici · InSiGHT",
        description="BA1 e BS1 richiedono di escludere che questa sia una variante patogenetica fondatrice.",
        choices=[["UNKNOWN", "Da verificare"], ["NOT_FOUNDER", "Esclusa come variante patogenetica fondatrice"],
                 ["FOUNDER", "Variante patogenetica fondatrice"]])


def review_key(identity, profile):
    policy = (profile or {}).get("parameters", {}).get("source_digest")
    if not required(profile) or not policy:
        raise ValueError("Il profilo non prevede una verifica delle varianti fondatrici")
    parts = [policy, identity["gene"], identity["disease"], identity["inheritance"],
             [identity[k] for k in ("assembly", "chromosome", "position", "reference", "alternate")]]
    if description(profile)["kind"] != "FOUNDER":
        parts.append(description(profile)["kind"])
    pm2 = profile.get("criteria", {}).get("PM2") or {}
    if pm2.get("paired_absence_sources"):
        # Earlier BRCA reviews covered benign founder/depth conditions only;
        # they cannot clear the newly introduced parent-coverage requirement.
        parts.append(dict(review_contract="BRCA_PAIRED_ABSENCE_COVERAGE_V1",
                          sources=pm2["paired_absence_sources"], minimum_coverage=pm2["minimum_coverage"]))
    return digest(parts)["value"]


@lru_cache(maxsize=2048)
def _latest(stamp, key):
    if stamp[1][0] is None:
        return None
    with closing(sqlite3.connect(Path(stamp[0]).as_uri() + "?mode=ro", uri=True)) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='population_founder_reviews'").fetchone():
            return None
        row = db.execute("SELECT review_json FROM population_founder_reviews WHERE review_key=? ORDER BY revision DESC LIMIT 1", (key,)).fetchone()
    return json.loads(row[0]) if row else None


def latest(identity, profile):
    if not required(profile):
        return None
    return copy.deepcopy(_latest(preferences.revision(), review_key(identity, profile)))


def settings(identity, profile):
    if not required(profile):
        return None
    review = latest(identity, profile)
    return dict(key=review_key(identity, profile), revision=review["revision"] if review else 0,
                state=review["state"] if review else "UNKNOWN", review=review, profile_digest=digest(profile)["value"],
                **description(profile))


def save(identity, profile, *, state, reference, note, expected_revision, profile_digest):
    key = review_key(identity, profile)
    if profile_digest != digest(profile)["value"]:
        raise preferences.PreferenceConflict("Profilo modificato: rileggi prima di salvare la verifica")
    if state not in {choice[0] for choice in description(profile)["choices"]}:
        raise ValueError("Esito della verifica della specifica non valido")
    if type(expected_revision) is not int or expected_revision < 0:
        raise ValueError("Revisione della verifica non valida")
    if not isinstance(reference, str) or not isinstance(note, str) or len(reference) > 2000 or len(note) > 2000:
        raise ValueError("Fonte e motivazione devono essere testo entro 2000 caratteri")
    reference, note = reference.strip(), note.strip()
    if state != "UNKNOWN" and (not reference or not note):
        raise ValueError("Indica fonte e motivazione della verifica delle varianti fondatrici")
    filename = preferences.path().resolve()
    filename.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(filename, timeout=30)) as db:
        db.execute("BEGIN IMMEDIATE")
        db.execute("CREATE TABLE IF NOT EXISTS population_founder_reviews (review_key TEXT NOT NULL, revision INTEGER NOT NULL, review_json TEXT NOT NULL, PRIMARY KEY(review_key,revision)) WITHOUT ROWID")
        row = db.execute("SELECT MAX(revision) FROM population_founder_reviews WHERE review_key=?", (key,)).fetchone()
        current = row[0] or 0
        if current != expected_revision:
            raise preferences.PreferenceConflict("Verifica modificata in un'altra scheda: rileggi prima di salvare")
        review = dict(key=key, revision=current + 1, state=state, reference=reference, note=note,
                      saved_at=datetime.now(timezone.utc).isoformat())
        db.execute("INSERT INTO population_founder_reviews VALUES (?,?,?)", (key, review["revision"], json.dumps(review, ensure_ascii=False, allow_nan=False)))
        db.commit()
    return review
