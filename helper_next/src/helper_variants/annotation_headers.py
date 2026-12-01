"""Recover omitted header facts from the exact, already indexed source VCF.

Only missing resource fields are added. Alleles, calls, annotation rows, release
IDs and existing provenance remain unchanged. No annotation is rerun.
"""
import gzip
import json
from pathlib import Path

from helper_variants import indexer, store


FIELDS = ("header_metadata", "info_definitions")


def _header(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    metadata, definitions, tags = [], {}, []
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#CHROM\t"):
                return dict(header_metadata=metadata, info_definitions=definitions), sorted(tags)
            if line.startswith("##INFO=<"):
                name = indexer._header_value(line, "ID")
                definitions[name] = dict(number=indexer._header_value(line, "Number"), definition=line.strip())
                if name in ("ANN", "CSQ") and indexer.FORMAT_RE.search(line):
                    tags.append(name)
            elif line.startswith("##"):
                metadata.append(line.strip())
            elif not line.startswith("#"):
                break
    raise ValueError("Original VCF has no complete #CHROM header: " + str(path))


def _token(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def recover_in_connection(db, *, run_dir=None):
    """Validate every candidate before issuing additive, transactional updates.

    The caller owns commit/rollback. Missing original files stay unresolved;
    changed sources and conflicting provenance fail without applying any plan.
    """
    plans, unavailable, planned = [], [], set()
    rows = db.execute(
        "SELECT ar.id,ar.annotator,ar.reference_build,ar.resources_json,r.source_path,r.reference_build AS run_build,"
        "s.relative_path,s.sha256,s.size_bytes FROM index_sources s JOIN runs r ON r.id=s.run_id "
        "JOIN annotation_releases ar ON ar.release_key=r.run_key||':original:'||substr(s.sha256,1,16) "
        "WHERE s.status='complete' ORDER BY ar.id").fetchall()
    for row in rows:
        if row["id"] in planned:
            continue
        resources = json.loads(row["resources_json"])
        missing = [key for key in FIELDS if key not in resources]
        if not missing:
            continue
        root = Path(row["source_path"]).resolve()
        if run_dir is not None and root != Path(run_dir).resolve():
            raise ValueError("Header recovery run does not match the indexed source directory")
        relative = Path(row["relative_path"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("Indexed VCF source path is outside the run")
        if not str(relative).endswith((".vcf", ".vcf.gz")):
            continue
        path = root / relative
        if not path.is_file():
            unavailable.append(dict(release_id=row["id"], source=str(relative), reason="Original VCF unavailable"))
            continue
        if resources.get("source_sha256") != row["sha256"] or row["reference_build"] != row["run_build"]:
            raise ValueError("Indexed annotation source digest or assembly is inconsistent")
        before = _token(path)
        if before[2] != row["size_bytes"] or indexer.sha256_file(path) != row["sha256"]:
            raise indexer.SourceChangedError("Original VCF changed: header recovery refused for " + str(relative))
        header, tags = _header(path)
        if _token(path) != before:
            raise indexer.SourceChangedError("Original VCF changed during header recovery: " + str(relative))
        if resources.get("info_tags") != tags or row["annotator"] != ("+".join(tags) if tags else "unannotated"):
            raise ValueError("Original VCF annotation tags conflict with the indexed release")
        if any(key in resources and resources[key] != header[key] for key in FIELDS):
            raise ValueError("Existing annotation header provenance conflicts with the original VCF")
        enriched = {**resources, **{key: header[key] for key in missing}}
        plans.append(dict(release_id=row["id"], source=str(relative), fields=missing,
                          source_sha256=row["sha256"], before=row["resources_json"],
                          after=json.dumps(enriched, sort_keys=True, separators=(",", ":"))))
        planned.add(row["id"])
    return plans, unavailable


def apply_plans(db, plans):
    for plan in plans:
        updated = db.execute("UPDATE annotation_releases SET resources_json=? WHERE id=? AND resources_json=?",
                             (plan["after"], plan["release_id"], plan["before"]))
        if updated.rowcount != 1:
            raise ValueError("Annotation provenance changed during recovery; retry against the current index")


def recover(database, *, run_dir=None, apply=False):
    """Preview by default; application commits all verified additions atomically."""
    with store.connect(database) as db:
        plans, unavailable = recover_in_connection(db, run_dir=run_dir)
        if apply and plans:
            apply_plans(db, plans)
    return dict(updated=len(plans) if apply else 0, pending=len(plans) if not apply else 0,
                releases=[{key: value for key, value in plan.items() if key not in ("before", "after")} for plan in plans],
                unavailable=unavailable)
