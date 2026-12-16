"""Disposable, versioned Priority results queried a page at a time."""
from contextlib import closing
import fcntl
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import tempfile

from helper_next.core import sample_table_cache
from helper_next.core.acmg_digest import digest
from helper_next.core.variant_detail_cache import file_revision
from helper_prioritization import engine, get_profile
from helper_variants import annotation_display, clinvar_adapter, clinvar_local, gene_phenotype, gnomad_frequency, liftover, quality_evidence, query, store


PAGED_SAMPLE_SIZE = 2000
VERSION = 2
_SCHEMA = """
CREATE TABLE manifest (value TEXT NOT NULL);
CREATE TABLE results (
    variant_id INTEGER PRIMARY KEY,
    priority REAL NOT NULL, raw_score REAL NOT NULL, band TEXT NOT NULL,
    gene TEXT NOT NULL, consequence TEXT NOT NULL, clinical_rank INTEGER NOT NULL,
    af REAL, depth REAL, vaf REAL, quality REAL,
    zygosities TEXT NOT NULL, chromosome TEXT NOT NULL,
    statuses TEXT NOT NULL, filter_data TEXT NOT NULL, payload TEXT NOT NULL
);
CREATE TABLE annotation_terms (
    kind TEXT NOT NULL, term TEXT NOT NULL, variant_id INTEGER NOT NULL,
    PRIMARY KEY (kind, term, variant_id)
) WITHOUT ROWID;
"""
_INDEXES = """
CREATE INDEX priority_desc ON results(priority DESC, raw_score DESC, variant_id);
CREATE INDEX priority_asc ON results(priority, raw_score, variant_id);
CREATE INDEX gene_order ON results((trim(gene) = ''), gene COLLATE NOCASE, variant_id);
CREATE INDEX af_order ON results(af, variant_id);
"""
_FILTER_NAMES = (
    "gene", "genes", "max_af", "include_missing_af", "population_frequency", "consequences",
    "clinical_significances", "inheritance_candidates", "family_evidence", "family_pattern",
    "priority_classes", "min_priority", "max_priority", "filter_mode", "filter_statuses",
    "zygosities", "min_depth", "min_vaf", "min_quality", "possible_compound",
)
_NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?", re.IGNORECASE)


class ViewChangedError(ValueError):
    """The next page belongs to an earlier generation or a different query."""


def page_mode_samples(samples):
    calls = {}
    for sample in samples:
        sample_id = sample["sample_id"]
        calls[sample_id] = calls.get(sample_id, 0) + sample["variant_count"]
    return {sample_id for sample_id, count in calls.items() if count >= PAGED_SAMPLE_SIZE}


def path(database, sample_id, scoring_version):
    directory = sample_table_cache.path(database, sample_id).parent
    profile_key = digest(scoring_version)["value"][:16]
    return directory / f"{int(sample_id)}.{profile_key}.sqlite"


def _encode(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def _signature(database, record, sample_id, profile):
    index = sample_table_cache.index_revision(database, include_acmg_source=False)
    with store.connect(database) as db:
        sample = query._require_sample(db, sample_id)
    paths = [
        clinvar_local.database_path(), gene_phenotype.cache_path(),
        gnomad_frequency.cache_path(), liftover.cache_path(),
        __file__, query.__file__, engine.__file__, annotation_display.__file__, clinvar_adapter.__file__,
        clinvar_local.__file__, gene_phenotype.__file__, gnomad_frequency.__file__,
        liftover.__file__, quality_evidence.__file__,
    ]
    report = quality_evidence.report_path(record.get("run_dir"), sample["display_name"])
    if report is not None:
        paths.append(report)
    # ClinVar exact matching can use the current reference and its index.
    from helper_next.core.acmg_reference import reference_record

    reference_config = os.environ.get("HELPER_ACMG_REFERENCE_CONFIG")
    if reference_config:
        paths.append(reference_config)
    for assembly in index[2]:
        selected, _ = reference_record(assembly, record)
        fasta = selected.get("run_config", {}).get("reference_fasta")
        configured = selected.get("tools_config", {}).get(assembly, {})
        for candidate in (fasta, configured.get("fasta") if isinstance(configured, dict) else None):
            if candidate:
                paths.extend((candidate, str(candidate) + ".fai"))
    return digest([VERSION, index, record, profile, [file_revision(file) for file in paths],
                   gnomad_frequency.FREQUENCY_RELEASE, gnomad_frequency.PARSER_VERSION,
                   gnomad_frequency.REGION_COVERAGE_POLICY, gnomad_frequency.REGION_COVERAGE_FLANK,
                   gnomad_frequency.REGION_COVERAGE_MAX_SPAN, gnomad_frequency.MIN_MEAN_COVERAGE,
                   gnomad_frequency.MIN_OVER_20])["value"]


def _number(value, maximum=None):
    if type(value) not in (int, float, str):
        return None
    if isinstance(value, str) and not _NUMBER.fullmatch(value.strip()):
        return None
    number = float(value)
    return number if math.isfinite(number) and number >= 0 and (maximum is None or number <= maximum) else None


def _clinical_rank(value):
    labels = set(re.split(r"[,|&]", value.strip().lower().replace(" ", "_")))
    for name, rank in (("pathogenic", 5), ("likely_pathogenic", 4), ("uncertain_significance", 3),
                       ("variant_of_uncertain_significance", 3), ("vus", 3), ("likely_benign", 2), ("benign", 1)):
        if name in labels:
            return rank
    return -1 if value.strip() in {"", "."} else 0


def _row(item):
    priority = item["priority"]
    filters = item.get("filter_data") or {}
    statuses = sorted({
        (query._canonical_filter_status(status)).upper()
        for value in (item.get("filter_status") or [])
        for status in re.split(r"[,;]", value)
        if status.strip()
    })
    payload = {key: value for key, value in item.items() if key != "filter_data"}
    representative = (item.get("display_annotations") or [item])[0]
    return (
        item["variant_id"], priority["normalized_score"], priority["score"], priority["band"],
        representative.get("gene") or "", representative.get("consequence") or "", _clinical_rank(item.get("clinical_significance") or ""),
        _number(item.get("population_af"), 1), _number(item.get("depth")), _number(item.get("allele_fraction"), 1),
        _number(item.get("quality")), _encode([value.lower() for value in item.get("zygosities", [])]),
        item["chromosome"].upper().removeprefix("CHR"), _encode(statuses), _encode(filters), _encode(payload),
    )


def _write(filename, result, signature):
    header = {key: value for key, value in result.items() if key not in {"items", "next_cursor", "limit"}}
    generation = digest([signature, header])["value"]
    manifest = dict(version=VERSION, signature=signature, generation=generation, header=header)
    with closing(sqlite3.connect(filename)) as db, db:
        db.executescript(_SCHEMA)
        db.executemany("INSERT INTO results VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", map(_row, result["items"]))
        db.executemany("INSERT OR IGNORE INTO annotation_terms VALUES (?,?,?)", _annotation_terms(result["items"]))
        db.executescript(_INDEXES)
        db.execute("INSERT INTO manifest VALUES (?)", (_encode(manifest),))
    return manifest


def _annotation_terms(items):
    for item in items:
        rows = (item.get("filter_data") or {}).get("annotations") or [item]
        for row in rows:
            if row.get("gene"):
                yield "gene", row["gene"].upper(), item["variant_id"]
            for term in (row.get("consequence") or "").lower().split("&"):
                if term:
                    yield "consequence", term, item["variant_id"]


def _filter_sql(filters, variant_id):
    clauses, parameters = [], []

    def add(clause, *values):
        clauses.append(clause)
        parameters.extend(values)

    def json_matches(column, values):
        return f"EXISTS (SELECT 1 FROM json_each({column}) WHERE value IN (SELECT value FROM json_each(?)))", _encode(values)

    if variant_id is not None:
        if type(variant_id) is not int or variant_id < 1:
            raise query.VariantQueryError("invalid variant id")
        add("r.variant_id = ?", variant_id)
    if filters["clinical_significances"]:
        unreported = "__not_reported__" in filters["clinical_significances"]
        classes = [item.lower().replace("_", " ") for item in filters["clinical_significances"] if item != "__not_reported__"]
        match, encoded = json_matches("r.filter_data -> '$.clinical_significances'", classes)
        missing = " OR COALESCE(json_array_length(r.filter_data, '$.clinical_significances'), 0) = 0" if unreported else ""
        add(f"({match}{missing})", encoded)

    for member, state in filters["family_pattern"]:
        match, encoded = json_matches("r.filter_data -> '$.family_carriers'", [member])
        add(match if state == "present" else "NOT " + match, encoded)
    if filters["priority_classes"]:
        add("r.band IN (SELECT value FROM json_each(?))", _encode(filters["priority_classes"]))
    if filters["zygosities"]:
        add(*json_matches("r.zygosities", filters["zygosities"]))
    for key, column, comparison in (
        ("min_priority", "priority", ">="), ("max_priority", "priority", "<="), ("min_depth", "depth", ">="),
        ("min_vaf", "vaf", ">="), ("min_quality", "quality", ">="),
    ):
        if filters[key] is not None:
            add(f"r.{column} {comparison} ?", filters[key])
    mode = filters["filter_mode"]
    if mode == "pass":
        add("NOT EXISTS (SELECT 1 FROM json_each(r.statuses) WHERE value NOT IN ('.', 'PASS'))")
    elif mode in {"selected", "exclude"}:
        match, encoded = json_matches("r.statuses", [status.upper() for status in filters["filter_statuses"]])
        add(match if mode == "selected" else "NOT " + match, encoded)

    # Match the same annotation in the same order as the complete browser table.
    # This leaves scoring tied to the prepared representative annotation.
    annotations, annotation_values = [], []
    if filters["genes"]:
        genes = _encode([gene.upper() for gene in filters["genes"]])
        add("r.variant_id IN (SELECT variant_id FROM annotation_terms WHERE kind = 'gene' AND term IN (SELECT value FROM json_each(?)))", genes)
        annotations.append("upper(a.value ->> '$.gene') IN (SELECT value FROM json_each(?))")
        annotation_values.append(genes)
    if filters["consequences"]:
        consequences = _encode([term.lower() for term in filters["consequences"]])
        add("r.variant_id IN (SELECT variant_id FROM annotation_terms WHERE kind = 'consequence' AND term IN (SELECT value FROM json_each(?)))", consequences)
        annotations.append("""EXISTS (SELECT 1 FROM json_each(?) t
            WHERE instr('&' || lower(COALESCE(a.value ->> '$.consequence', '')) || '&', '&' || t.value || '&') > 0)""")
        annotation_values.append(consequences)

    maf = filters["max_af"]
    custom_maf = maf is not None and filters["population_frequency"] != "MAX_AF"
    inheritance, family = filters["inheritance_candidates"], filters["family_evidence"]
    use_annotation = annotations or custom_maf or "compound" in inheritance or "parental_compound" in family
    join, join_parameters = "", []
    if use_annotation:
        records = """CASE WHEN json_array_length(r.filter_data, '$.annotations') > 0
            THEN r.filter_data -> '$.annotations'
            ELSE json_array(json_object('gene', r.gene, 'consequence', r.consequence)) END"""
        where = " WHERE " + " AND ".join(annotations) if annotations else ""
        join = f""" JOIN json_each({records}) selected ON selected.key = (
            SELECT a.key FROM json_each({records}) a{where} ORDER BY a.key LIMIT 1)"""
        join_parameters = annotation_values
    if maf is not None:
        value = "r.af" if not custom_maf else "valid_frequency(json_extract(selected.value, ?))"
        if filters["include_missing_af"]:
            value = f"COALESCE({value}, -1)"
        frequency_path = ("$.population_frequencies." + filters["population_frequency"],) if custom_maf else ()
        add(f"{value} <= ?", *frequency_path, maf)

    inheritance_checks = {
        "compound": "selected.value ->> '$.compound' = 1",
        "dominant": "EXISTS (SELECT 1 FROM json_each(r.zygosities) WHERE value = 'het')",
        "recessive": "EXISTS (SELECT 1 FROM json_each(r.zygosities) WHERE value = 'hom_alt')",
        "x_linked": "r.chromosome = 'X'", "y_linked": "r.chromosome = 'Y'",
        "mitochondrial": "r.chromosome IN ('M', 'MT')",
    }
    if inheritance:
        add("(" + " OR ".join(inheritance_checks[item] for item in inheritance) + ")")
    if family:
        ordinary, encoded = json_matches("r.filter_data -> '$.family_evidence'", family)
        compound = " OR selected.value ->> '$.parental_compound' = 1" if "parental_compound" in family else ""
        add(f"({ordinary}{compound})", encoded)
    where = " WHERE " + " AND ".join(clauses) if clauses else ""
    return join + where, join_parameters + parameters


def _read_page(db, manifest, sample_id, selection, cursor, limit, sort, direction, clauses, parameters, genes):
    cursor_key = digest([selection, manifest["generation"]])["value"]
    offset = 0
    if cursor:
        try:
            offset = query._decode_offset_cursor(cursor, sample_id, cursor_key)
        except query.VariantQueryError as exc:
            raise ViewChangedError("Prepared variant page changed. Reload the first page.") from exc
    expression = {
        "priority": f"r.priority {direction}, r.raw_score {direction}",
        "gene": f"trim(r.gene) = '', r.gene COLLATE NOCASE {direction}",
        "consequence": f"trim(r.consequence) = '', r.consequence {direction}",
        "population_af": f"r.af {direction}",
        "clinical_significance": f"r.clinical_rank {direction}",
    }[sort]
    sort_projection, sort_parameters = "", ()
    if genes and sort in {"gene", "consequence"}:
        # Match the browser's first representative in the active panel before paginating.
        sort_projection = f""", COALESCE((
            SELECT a.value ->> '$.{sort}' FROM json_each(r.payload, '$.display_annotations') a
            WHERE a.value ->> '$.gene' COLLATE NOCASE IN (SELECT value FROM json_each(?))
            ORDER BY a.key LIMIT 1
        ), r.{sort}) AS display_order"""
        sort_parameters = (_encode(genes),)
        collation = " COLLATE NOCASE" if sort == "gene" else ""
        expression = f"trim(display_order) = '', display_order{collation} {direction}"
    db.create_function("valid_frequency", 1, lambda raw: _number(raw, 1), deterministic=True)
    rows = db.execute("SELECT r.payload, r.filter_data" + sort_projection + " FROM results r" + clauses
                      + f" ORDER BY {expression}, r.variant_id LIMIT ? OFFSET ?",
                      (*sort_parameters, *parameters, limit + 1, offset)).fetchall()
    return dict(manifest["header"], items=[dict(json.loads(row[0]), filter_data=json.loads(row[1])) for row in rows[:limit]],
                limit=limit, page_offset=offset, sort_by=sort, sort_direction=direction,
                next_cursor=query._encode_offset_cursor(sample_id, offset + limit, cursor_key) if len(rows) > limit else None,
                previous_cursor=query._encode_offset_cursor(sample_id, max(0, offset - limit), cursor_key) if offset else None)


def _open_view(filename):
    return sqlite3.connect(filename.absolute().as_uri() + "?mode=ro", uri=True)


def _read(filename, signature, read):
    try:
        with closing(_open_view(filename)) as db:
            manifest = json.loads(db.execute("SELECT value FROM manifest").fetchone()[0])
            if manifest["version"] == VERSION and manifest["signature"] == signature:
                return read(db, manifest)
    except (OSError, sqlite3.Error, json.JSONDecodeError, KeyError, TypeError):
        return None
    return None


def _build_view(filename, current_signature, build, read):
    signature = current_signature()
    parent = filename.parent if filename is not None else None
    with tempfile.TemporaryDirectory(prefix="helper-priority-", dir=parent) as directory:
        staged = Path(directory) / "view.sqlite"
        result = build()
        manifest = _write(staged, result, signature)
        if signature != current_signature():
            raise ViewChangedError("Priority inputs changed during preparation. Reload the first page.")
        # An absent local snapshot is a known input state. Installing it changes
        # the signature. Errors reading an installed snapshot stay retryable.
        cacheable = filename is not None and (result.get("clinvar_status") != "ERROR" or not clinvar_local.database_path().exists())
        readable = staged
        status = "bypass"
        if cacheable:
            try:
                os.replace(staged, filename)
                readable = filename
                status = "miss"
            except OSError:
                pass
        with closing(_open_view(readable)) as db:
            response = read(db, manifest)
        if signature != current_signature():
            raise ViewChangedError("Priority inputs changed during preparation. Reload the first page.")
        return response, status


def _get_or_build(filename, current_signature, build, read):
    signature = current_signature()
    cached = _read(filename, signature, read)
    if cached is not None and current_signature() == signature:
        return cached, "hit"
    try:
        filename.parent.mkdir(parents=True, exist_ok=True)
        lock = filename.with_suffix(".lock").open("a+b")
    except OSError:
        return _build_view(None, current_signature, build, read)
    with lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX)
        except OSError:
            return _build_view(None, current_signature, build, read)
        signature = current_signature()
        cached = _read(filename, signature, read)
        if cached is not None and current_signature() == signature:
            return cached, "hit"
        return _build_view(filename, current_signature, build, read)


def page(database, record, identifier, sample_id, options):
    if options.get("load_all"):
        raise query.VariantQueryError("prepared variant views are paginated")
    try:
        profile = get_profile(options.get("scoring_version"))
    except KeyError:
        raise query.VariantQueryError("Unknown Priority scoring version") from None
    limit = query._page_size(options.get("limit"))
    sort, direction = query._variant_sort(options.get("sort_by"), options.get("sort_direction"))
    filters = query._variant_filters(**{key: options[key] for key in _FILTER_NAMES if key in options})
    if any(not math.isfinite(filters[key]) for key in ("max_af", "min_priority", "max_priority", "min_depth", "min_vaf", "min_quality")
           if filters[key] is not None):
        raise query.VariantQueryError("invalid numeric variant filter")
    if filters["family_pattern"]:
        requested = {member for member, _ in filters["family_pattern"]}
        if not requested.issubset(query._family_member_ids(database, sample_id)):
            raise query.VariantQueryError("family pattern contains a sample outside the current family")
    variant_id = options.get("variant_id")
    clauses, parameters = _filter_sql(filters, variant_id)
    selection = digest([identifier, filters, variant_id, sort, direction, limit])["value"]
    filename = path(database, sample_id, profile["version"])

    def current_signature():
        return _signature(database, record, sample_id, profile)

    def build():
        return query.list_variants(database, sample_id, record=record, load_all=True, scoring_version=profile["version"])

    def read(db, manifest):
        return _read_page(db, manifest, sample_id, selection, options.get("cursor"), limit, sort, direction,
                          clauses, parameters, filters["genes"])

    return _get_or_build(filename, current_signature, build, read)


def cached_priority(database, record, sample_id, variant_id, scoring_version, clinvar_snapshot):
    """Use a prepared row for the detail, with a fallback to ordinary scoring."""
    try:
        profile = get_profile(scoring_version)
        filename = path(database, sample_id, profile["version"])
        if not filename.is_file():
            return None
        signature = _signature(database, record, sample_id, profile)

        def read(db, manifest):
            if manifest["header"].get("clinvar_snapshot_id") != clinvar_snapshot or manifest["header"].get("clinvar_status") == "ERROR":
                return None
            row = db.execute("SELECT payload FROM results WHERE variant_id = ?", (variant_id,)).fetchone()
            return json.loads(row[0])["priority"] if row else None

        priority = _read(filename, signature, read)
        if priority is not None and _signature(database, record, sample_id, profile) == signature:
            return priority
    except (OSError, sqlite3.Error, ValueError, KeyError, TypeError):
        pass
    return None
