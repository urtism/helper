"""Disposable sample table responses, qualified by their current local inputs.

Each sample keeps one atomically replaced response. No clinical/audit data live
here. Hits return serialized JSON directly, including across server restarts.
"""
import fcntl
from contextlib import closing
import hashlib
import inspect
import json
from pathlib import Path
import os
import sqlite3
import tempfile

from helper_next.core import acmg_automatic_store, acmg_classification, acmg_evaluation
from helper_next.core import acmg_population, acmg_population_automatic, acmg_population_rules, acmg_pvs1_store, acmg_work_queue
from helper_next.core.acmg_digest import digest
from helper_next.core.variant_detail_cache import file_revision
from helper_prioritization import RULESET_VERSION
from helper_variants import annotation_display, clinvar_local, gene_phenotype, gnomad_frequency, liftover, quality_evidence, query, store, table_transport


FORMAT = 'helper-sample-table-cache-1'
_DEFAULTS = {name: parameter.default for name, parameter in inspect.signature(query._list_variants).parameters.items()
             if parameter.default is not inspect.Parameter.empty}
_DEFAULTS['sort_by'], _DEFAULTS['sort_direction'] = query._variant_sort(_DEFAULTS['sort_by'], _DEFAULTS['sort_direction'])


def _key(identifier, options):
    sort_by, sort_direction = query._variant_sort(options.get('sort_by'), options.get('sort_direction'))
    options = dict(options, sort_by=sort_by, sort_direction=sort_direction)
    return digest([identifier, {key: value for key, value in options.items()
                               if key not in _DEFAULTS or value != _DEFAULTS[key]}])['value']


def path(database, sample_id):
    return Path(str(Path(database).resolve()) + '.sample-tables') / (str(int(sample_id)) + '.json')


def index_revision(database, *, include_acmg_source=True):
    with store.connect(database) as db:
        queue = acmg_work_queue.metadata(db)
        builds = [row[0] for row in db.execute('SELECT DISTINCT reference_build FROM runs ORDER BY reference_build')]
        sources = [list(row) for row in db.execute('SELECT relative_path,sha256,status FROM index_sources ORDER BY id')]
    stat = Path(database).stat()
    # Run progress writes must not invalidate the tables just prepared. Queue
    # triggers instead track annotation, call, sample and variant input edits.
    index = file_revision(database) if queue is None else [stat.st_dev, stat.st_ino, queue['format'], queue['input_revision']]
    if queue is not None and include_acmg_source:
        index.append(queue['source_revision'])
    return [index, sources, builds]


def signature(database, record, dependencies):
    index = index_revision(database)
    paths = [clinvar_local.database_path(), gene_phenotype.cache_path(), gnomad_frequency.cache_path(), liftover.cache_path()]
    if record.get('run_dir'):
        paths.append(acmg_pvs1_store.path(record['run_dir']))
    paths.extend(dependencies)
    # Code updates also invalidate disposable responses when a scientific
    # module's version constant has not changed.
    paths.extend(module.__file__ for module in (query, annotation_display, quality_evidence, table_transport, acmg_automatic_store, acmg_classification,
                                              acmg_evaluation, acmg_population,
                                              acmg_population_automatic, gnomad_frequency))
    paths.extend((__file__, Path(__file__).parents[1] / 'api' / 'variants.py'))
    return digest([FORMAT, index, record, [file_revision(filename) for filename in paths],
                   RULESET_VERSION, acmg_population_rules.revision(),
                   gnomad_frequency.FREQUENCY_RELEASE, gnomad_frequency.PARSER_VERSION,
                   [gnomad_frequency.REGION_COVERAGE_POLICY, gnomad_frequency.REGION_COVERAGE_FLANK,
                    gnomad_frequency.REGION_COVERAGE_MAX_SPAN, gnomad_frequency.MIN_MEAN_COVERAGE, gnomad_frequency.MIN_OVER_20],
                   [acmg_automatic_store.source_revision(build, record) for build in index[2]]])['value']


def _sample_dependencies(database, record, sample_id):
    run_dir = record.get('run_dir')
    if not run_dir:
        return []
    with store.connect(database) as db:
        sample = db.execute('SELECT sample_key, display_name FROM samples WHERE id=?', (int(sample_id),)).fetchone()
    if not sample:
        return []
    report = quality_evidence.report_path(run_dir, sample['display_name'])
    dependencies = [str(report)] if report is not None else []
    filename = acmg_pvs1_store.path(run_dir)
    if not filename.is_file():
        return dependencies
    with closing(sqlite3.connect(filename.resolve().as_uri() + '?mode=ro', uri=True)) as db:
        if not db.execute("SELECT 1 FROM sqlite_master WHERE name='automatic_classifications'").fetchone():
            return dependencies
        dependencies.extend(row[0] for row in db.execute(
            "SELECT DISTINCT refs.key FROM automatic_classifications a, "
            "json_each(a.snapshot_json,'$.reference_files') refs "
            "WHERE json_extract(a.identity_json,'$.sample')=? ORDER BY refs.key", (sample['sample_key'],)))
    return dependencies


def _read(filename, key, database, record):
    try:
        with filename.open('rb') as handle:
            header = json.loads(handle.readline(2 * 1024 * 1024))
            if header['format'] != FORMAT or header['key'] != key:
                return None
            current = signature(database, record, header['dependencies'])
            if header['signature'] != current:
                return None
            body = handle.read()
        if hashlib.sha256(body).hexdigest() != header['body_sha256']:
            return None
        if current == signature(database, record, header['dependencies']):
            return body
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error):
        pass
    return None


def _write(filename, header, body):
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=filename.parent, prefix=filename.name + '.', delete=False) as handle:
            temporary = Path(handle.name)
            handle.write(json.dumps(header, separators=(',', ':')).encode() + b'\n')
            handle.write(body)
        os.replace(temporary, filename)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def get_or_build(database, record, identifier, sample_id, options, build):
    """The builder returns (JSON bytes, cacheable); source errors stay retryable."""
    filename, key = path(database, sample_id), _key(identifier, options)
    cached = _read(filename, key, database, record)
    if cached is not None:
        return cached, 'hit'
    try:
        filename.parent.mkdir(parents=True, exist_ok=True)
        lock = filename.with_suffix('.lock').open('a+b')
    except OSError:
        return build()[0], 'bypass'
    with lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX)
        except OSError:
            return build()[0], 'bypass'
        cached = _read(filename, key, database, record)
        if cached is not None:
            return cached, 'hit'
        try:
            dependencies = _sample_dependencies(database, record, sample_id)
            before = signature(database, record, dependencies)
        except (OSError, ValueError, sqlite3.Error):
            return build()[0], 'bypass'
        body, cacheable = build()
        try:
            # Never publish a receipt for inputs changed during computation.
            if cacheable and before == signature(database, record, dependencies):
                _write(filename, dict(format=FORMAT, key=key, signature=before, dependencies=dependencies,
                                     body_sha256=hashlib.sha256(body).hexdigest()), body)
                return body, 'miss'
        except (OSError, ValueError, sqlite3.Error):
            pass  # Optional cache failures cannot prevent sample loading.
    return body, 'bypass'
