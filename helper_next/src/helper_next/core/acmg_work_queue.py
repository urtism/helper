"""Rebuildable, run-local ACMG jobs and transactional input-change receipts.

No clinical results live here. Jobs are acknowledged only after the evaluator's
durable result commit. Input edits reopen affected jobs; revision checks prevent
acknowledging a result whose input changed while it was being computed.
"""
from contextlib import contextmanager

from helper_variants import store


VERSION = 1
BATCH_SIZE = 50
BUILD_BATCH_SIZE = 10000
NEXT_BATCH_SQL = ("SELECT sample_id,variant_id,revision FROM acmg_jobs INDEXED BY acmg_jobs_pending "
                  "WHERE done=0 ORDER BY sample_id,variant_id LIMIT ?")


def metadata(db):
    if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='acmg_job_queue'").fetchone():
        return None
    return dict(db.execute("SELECT * FROM acmg_job_queue WHERE singleton=1").fetchone())


def input_revision(db):
    row = metadata(db)
    return row["input_revision"] if row else 0


def _initialize(db):
    for sql in (
        "CREATE TABLE IF NOT EXISTS acmg_job_queue(singleton INTEGER PRIMARY KEY CHECK(singleton=1),"
        "format INTEGER NOT NULL,source_revision TEXT NOT NULL,total INTEGER NOT NULL DEFAULT 0,"
        "completed INTEGER NOT NULL DEFAULT 0,errors INTEGER NOT NULL DEFAULT 0,input_revision INTEGER NOT NULL DEFAULT 0,"
        "building INTEGER NOT NULL DEFAULT 1,build_analysis INTEGER NOT NULL DEFAULT 0,build_variant INTEGER NOT NULL DEFAULT 0)",
        "CREATE TABLE IF NOT EXISTS acmg_jobs(sample_id INTEGER NOT NULL,variant_id INTEGER NOT NULL,"
        "revision INTEGER NOT NULL DEFAULT 1,done INTEGER NOT NULL DEFAULT 0 CHECK(done IN (0,1)),"
        "errors INTEGER NOT NULL DEFAULT 0,PRIMARY KEY(sample_id,variant_id)) WITHOUT ROWID",
        "CREATE INDEX IF NOT EXISTS acmg_jobs_pending ON acmg_jobs(sample_id,variant_id) WHERE done=0",
        "CREATE INDEX IF NOT EXISTS acmg_jobs_variant ON acmg_jobs(variant_id,sample_id)",
        "CREATE INDEX IF NOT EXISTS acmg_jobs_failed ON acmg_jobs(sample_id,variant_id) WHERE done=1 AND errors>0",
        "CREATE TABLE IF NOT EXISTS acmg_job_changes(kind TEXT NOT NULL,key1 INTEGER NOT NULL,key2 INTEGER NOT NULL DEFAULT 0,"
        "PRIMARY KEY(kind,key1,key2)) WITHOUT ROWID",
    ):
        db.execute(sql)
    db.execute("INSERT OR IGNORE INTO acmg_job_queue(singleton,format,source_revision) VALUES (1,?,'')", (VERSION,))
    if metadata(db)["format"] != VERSION:
        raise ValueError("Unsupported ACMG work queue version")
    # Triggers are installed once, alongside the first queue, including on old
    # indexes. Their small deduplicated change set commits with the input edit.
    def change(kind, key1, key2="0"):
        return ("INSERT OR IGNORE INTO acmg_job_changes VALUES ('" + kind + "'," + key1 + "," + key2 + ");")
    for table in ("calls", "annotations", "variants", "analyses", "samples", "annotation_releases"):
        for operation in ("INSERT", "UPDATE", "DELETE"):
            prefixes = ("OLD", "NEW") if operation == "UPDATE" else ("OLD",) if operation == "DELETE" else ("NEW",)
            statements = []
            for prefix in prefixes:
                if table == "calls":
                    statements.append("INSERT OR IGNORE INTO acmg_job_changes SELECT 'job',sample_id," + prefix +
                                      ".variant_id FROM analyses WHERE id=" + prefix + ".analysis_id;")
                elif table in ("annotations", "variants"):
                    statements.append(change("variant", prefix + (".id" if table == "variants" else ".variant_id")))
                elif table in ("samples", "analyses"):
                    statements.append(change("sample", prefix + (".id" if table == "samples" else ".sample_id")))
                else:
                    statements.append(change("release", prefix + ".id"))
            when = ""
            if operation == "UPDATE":
                columns = [row[1] for row in db.execute("PRAGMA table_info(" + table + ")")]
                comparisons = []
                for column in columns:
                    if table == "variants" and column == "metadata_json":
                        comparisons.append("json_remove(OLD.metadata_json,'$.gnomad_enrichment') IS NOT "
                                           "json_remove(NEW.metadata_json,'$.gnomad_enrichment')")
                    else:
                        comparisons.append("OLD." + column + " IS NOT NEW." + column)
                when = " WHEN " + " OR ".join(comparisons)
            db.execute("CREATE TRIGGER IF NOT EXISTS acmg_queue_" + table + "_" + operation.lower() + " AFTER "
                       + operation + " ON " + table + when + " BEGIN " + "".join(statements)
                       + "UPDATE acmg_job_queue SET input_revision=input_revision+1 WHERE singleton=1; END")


class WorkQueue:
    def __init__(self, db):
        self.db = db

    @contextmanager
    def transaction(self):
        with self.db:
            self.db.execute("BEGIN IMMEDIATE")
            yield

    def initialize(self, source_revision, *, reset=False, retry_errors=False):
        with self.transaction():
            _initialize(self.db)
            previous = self.stats()
            if reset or previous["source_revision"] != source_revision:
                self.db.execute("UPDATE acmg_jobs SET revision=revision+1,done=0,errors=0")
                self.db.execute("UPDATE acmg_job_queue SET source_revision=?,completed=0,errors=0 WHERE singleton=1", (source_revision,))
            elif retry_errors and previous["errors"]:
                reopened = self.db.execute("UPDATE acmg_jobs SET revision=revision+1,done=0,errors=0 "
                                           "WHERE done=1 AND errors>0").rowcount
                self.db.execute("UPDATE acmg_job_queue SET completed=completed-?,errors=0 WHERE singleton=1", (reopened,))

    def stats(self):
        return metadata(self.db)

    def build(self, stopping, checkpoint=lambda: None):
        """Resume a bounded indexed scan per analysis; no DISTINCT cohort rescan."""
        while self.stats()["building"] and not stopping():
            with self.transaction():
                state = self.stats()
                analysis = self.db.execute("SELECT id,sample_id FROM analyses WHERE id>=? ORDER BY id LIMIT 1",
                                           (state["build_analysis"],)).fetchone()
                if analysis is None:
                    self.db.execute("UPDATE acmg_job_queue SET building=0 WHERE singleton=1")
                else:
                    after = state["build_variant"] if analysis["id"] == state["build_analysis"] else 0
                    rows = self.db.execute("SELECT DISTINCT c.variant_id FROM calls c JOIN variants v ON v.id=c.variant_id "
                                           "WHERE c.analysis_id=? AND c.variant_id>? AND " + store.SEQUENCE_VARIANT_FILTER +
                                           " ORDER BY c.variant_id LIMIT ?", (analysis["id"], after, BUILD_BATCH_SIZE)).fetchall()
                    inserted = self.db.executemany("INSERT OR IGNORE INTO acmg_jobs(sample_id,variant_id) VALUES (?,?)",
                                                  [(analysis["sample_id"], row[0]) for row in rows]).rowcount
                    more = len(rows) == BUILD_BATCH_SIZE
                    self.db.execute("UPDATE acmg_job_queue SET total=total+?,build_analysis=?,build_variant=? WHERE singleton=1",
                                    (inserted, analysis["id"] if more else analysis["id"] + 1, rows[-1][0] if more else 0))
            checkpoint()
        return not self.stats()["building"]

    def _counts(self, where, parameters):
        return self.db.execute("SELECT COUNT(*),COALESCE(SUM(done),0),COALESCE(SUM(errors),0) FROM acmg_jobs WHERE "
                               + where, parameters).fetchone()

    def _reconcile(self, kind, key1, key2):
        if kind == "variant":
            where, eligible, parameters = "variant_id=?", "c.variant_id=?", (key1,)
        elif kind == "sample":
            where, eligible, parameters = "sample_id=?", "a.sample_id=?", (key1,)
        else:
            where, eligible, parameters = "sample_id=? AND variant_id=?", "a.sample_id=? AND c.variant_id=?", (key1, key2)
        before = self._counts(where, parameters)
        self.db.execute("UPDATE acmg_jobs SET revision=revision+1,done=0,errors=0 WHERE " + where, parameters)
        self.db.execute("DELETE FROM acmg_jobs WHERE " + where + " AND NOT EXISTS (SELECT 1 FROM calls c "
                        "JOIN analyses a ON a.id=c.analysis_id JOIN variants v ON v.id=c.variant_id "
                        "WHERE a.sample_id=acmg_jobs.sample_id AND c.variant_id=acmg_jobs.variant_id AND "
                        + store.SEQUENCE_VARIANT_FILTER + ")", parameters)
        self.db.execute("INSERT OR IGNORE INTO acmg_jobs(sample_id,variant_id) SELECT DISTINCT a.sample_id,c.variant_id "
                        "FROM calls c JOIN analyses a ON a.id=c.analysis_id JOIN variants v ON v.id=c.variant_id WHERE "
                        + eligible + " AND " + store.SEQUENCE_VARIANT_FILTER, parameters)
        after = self._counts(where, parameters)
        self.db.execute("UPDATE acmg_job_queue SET total=total+?,completed=completed+?,errors=errors+? WHERE singleton=1",
                        tuple(after[index] - before[index] for index in range(3)))

    def synchronize(self, stopping=lambda: False):
        """Consume input receipts atomically; memory is bounded by dirty-key batch."""
        while not stopping():
            with self.transaction():
                changes = self.db.execute("SELECT kind,key1,key2 FROM acmg_job_changes ORDER BY kind,key1,key2 LIMIT 100").fetchall()
                if not changes:
                    return
                for kind, key1, key2 in changes:
                    if kind == "release":
                        self.db.execute("INSERT OR IGNORE INTO acmg_job_changes SELECT DISTINCT 'variant',variant_id,0 "
                                        "FROM annotations WHERE release_id=?", (key1,))
                    else:
                        self._reconcile(kind, key1, key2)
                    self.db.execute("DELETE FROM acmg_job_changes WHERE kind=? AND key1=? AND key2=?", (kind, key1, key2))

    def next_batch(self, limit=BATCH_SIZE):
        return self.db.execute(NEXT_BATCH_SQL, (max(1, min(int(limit), BATCH_SIZE)),)).fetchall()

    def acknowledge(self, results):
        """Results must already be durable; obsolete revisions remain pending."""
        if not results:
            return
        with self.transaction():
            completed = errors = 0
            for row, error_count in results:
                sample, variant = row["sample_id"], row["variant_id"]
                updated = self.db.execute("UPDATE acmg_jobs SET done=1,errors=? WHERE sample_id=? AND variant_id=? "
                    "AND revision=? AND done=0 "
                    "AND NOT EXISTS(SELECT 1 FROM acmg_job_changes WHERE kind='job' AND key1=? AND key2=?) "
                    "AND NOT EXISTS(SELECT 1 FROM acmg_job_changes WHERE kind='variant' AND key1=?) "
                    "AND NOT EXISTS(SELECT 1 FROM acmg_job_changes WHERE kind='sample' AND key1=?) "
                    "AND NOT EXISTS(SELECT 1 FROM acmg_job_changes WHERE kind='release')",
                    (error_count, sample, variant, row["revision"], sample, variant, variant, sample)).rowcount
                completed += updated
                errors += updated * error_count
            self.db.execute("UPDATE acmg_job_queue SET completed=completed+?,errors=errors+? WHERE singleton=1", (completed, errors))


@contextmanager
def connect(database):
    with store.connect(database) as db:
        yield WorkQueue(db)
