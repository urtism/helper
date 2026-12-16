"""Prepared sample tables survive reopening and invalidate on biological edits."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
import threading

import pytest

from helper_next.api import variants as api
from helper_next.core import acmg_work_queue, acmg_population_preferences, sample_table_cache as cache, sample_variant_view
from helper_variants import query, store
from test_clinvar_integration import install, at
from test_variant_detail_optimization import local_entry


@pytest.fixture
def prepared(tmp_path, monkeypatch):
    database, sample, other, record = local_entry(tmp_path, monkeypatch)
    record['id'] = 'RUN'
    install(tmp_path, monkeypatch, [at(1)])
    with acmg_work_queue.connect(database) as queue:
        queue.initialize('local-sources')
        queue.build(lambda: False)
    builds = []
    original = api._build_sample_table
    def build(*args, **kwargs):
        builds.append(args[2])
        return original(*args, **kwargs)
    monkeypatch.setattr(api, '_build_sample_table', build)
    def read(**kwargs):
        return api.sample_variants('RUN', sample, limit=200, load_all=True, compact=True, **kwargs)
    return database, sample, other, record, builds, read


def test_cached_table_skips_priority_and_acmg_and_survives_a_new_process(prepared, monkeypatch):
    database, sample, _, record, builds, read = prepared
    first = read()
    assert first.headers['X-Helper-Sample-Cache'] == 'miss'
    second = read()
    assert second.body == first.body and second.headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample]
    script = '''import hashlib,json,sys
from helper_next.core.sample_table_cache import get_or_build
def forbidden():
    raise AssertionError('Reopening must not rebuild Priority or ACMG')
body,status=get_or_build(sys.argv[1],json.loads(sys.argv[2]),'RUN',int(sys.argv[3]),dict(limit=200,load_all=True),forbidden)
print(status,hashlib.sha256(body).hexdigest())
'''
    result = subprocess.run([sys.executable, '-c', script, str(database), json.dumps(record), str(sample)],
                            capture_output=True, text=True, timeout=20)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == 'hit ' + hashlib.sha256(first.body).hexdigest()


def test_prepared_pages_reuse_global_priority_for_paging_filters_and_sort(prepared, monkeypatch):
    database, sample, _, record, _, _ = prepared
    expected = query.list_variants(database, sample, record=record, load_all=True)['items']

    def page(**options):
        response = api.sample_variants('RUN', sample, limit=1, prepared=True, **options)
        return json.loads(response.body), response.headers['X-Helper-Sample-View']

    first, status = page()
    assert status == 'miss'
    assert first['items'][0]['variant_id'] == expected[0]['variant_id']
    assert first['previous_cursor'] is None
    monkeypatch.setattr(query, 'score_variant', lambda *args, **kwargs: pytest.fail('A prepared page must reuse Priority'))
    second, status = page(cursor=first['next_cursor'])
    assert status == 'hit' and second['items'][0]['variant_id'] == expected[1]['variant_id']
    previous, _ = page(cursor=second['previous_cursor'])
    assert previous == first
    filtered, status = page(gene='GENE2')
    expected_gene = next(item for item in expected if item['gene'] == 'GENE2')
    assert status == 'hit' and filtered['items'][0]['priority'] == expected_gene['priority']
    ascending, status = page(sort_direction='asc')
    assert status == 'hit' and ascending['items'][0]['variant_id'] == query._sort_priority(expected, 'asc')[0]['variant_id']
    script = '''import json,sys
from pathlib import Path
from helper_next.core.sample_variant_view import page
from helper_variants import query
def forbidden(*args, **kwargs):
    raise AssertionError('Prepared priorities must survive process restart')
query.list_variants=forbidden
payload,status=page(Path(sys.argv[1]),json.loads(sys.argv[2]),'RUN',int(sys.argv[3]),dict(limit=1))
print(status,payload['items'][0]['variant_id'])
'''
    reopened = subprocess.run([sys.executable, '-c', script, str(database), json.dumps(record), str(sample)],
                              capture_output=True, text=True, timeout=20)
    assert reopened.returncode == 0, reopened.stderr
    assert reopened.stdout.strip() == f"hit {expected[0]['variant_id']}"


def test_annotation_display_reuses_mane_and_orders_paged_genes_within_panel(prepared, monkeypatch):
    database, sample, _, record, _, _ = prepared
    with store.connect(database) as db:
        release = db.execute("SELECT id FROM annotation_releases").fetchone()[0]
        store.record_annotation(db, 1, release, gene="GENE1", transcript="TX-MANE.1", impact="MODERATE",
                                consequence="missense_variant", hgvsc="c.8A>G",
                                metadata={"fields": {"MANE_SELECT": "NM_000001.1", "EXON": "3/6"}})
        store.record_annotation(db, 1, release, gene="GENE1", transcript="TX-STOP.1", impact="HIGH",
                                consequence="stop_gained", metadata={"fields": {"MANE_PLUS_CLINICAL": "NM_000002.1"}})
        store.record_annotation(db, 1, release, gene="ZETA", transcript="TX-ZETA.1", impact="HIGH",
                                consequence="stop_gained", canonical=True)
        store.record_annotation(db, 3, release, gene="GENE2", transcript="TX-3-ALT", impact="MODERATE",
                                consequence="missense_variant")

    items = query.list_variants(database, sample, record=record, load_all=True)["items"]
    first_item = next(item for item in items if item["variant_id"] == 1)
    zeta, gene1 = first_item["display_annotations"]
    assert (zeta["gene"], zeta["transcript_type"], zeta["impact"]) == ("ZETA", "Canonical", "HIGH")
    assert (gene1["gene"], gene1["transcript"], gene1["transcript_type"], gene1["exon_intron"]) == (
        "GENE1", "TX-MANE.1", "MANE Select", "Exon 3/6")
    assert gene1["more_severe_transcript"] == dict(transcript="TX-STOP.1", transcript_type="MANE Plus Clinical",
                                                  consequence="stop_gained", impact="HIGH")
    assert next(item for item in items if item["variant_id"] == 3)["display_annotations"][0]["transcript"] == "TX-3-ALT"

    unfiltered, status = sample_variant_view.page(database, record, "RUN", sample, dict(limit=1, sort_by="gene"))
    assert status == "miss" and unfiltered["items"][0]["variant_id"] == 2
    monkeypatch.setattr(query, "score_variant", lambda *args, **kwargs: pytest.fail("Panel display must reuse Priority"))
    filtered, status = sample_variant_view.page(database, record, "RUN", sample,
                                                 dict(limit=1, sort_by="gene", genes=["GENE1", "GENE2"]))
    assert status == "hit" and filtered["items"][0]["variant_id"] == 1
    assert filtered["items"][0]["display_annotations"] == first_item["display_annotations"]
    assert filtered["items"][0]["priority"] == first_item["priority"]
    second, status = sample_variant_view.page(database, record, "RUN", sample,
                                               dict(limit=1, sort_by="gene", genes=["GENE1", "GENE2"],
                                                    cursor=filtered["next_cursor"]))
    assert status == "hit" and second["items"][0]["variant_id"] == 2


def test_prepared_pages_invalidate_on_clinvar_but_reuse_priority_after_worksheet_save(prepared, tmp_path, monkeypatch):
    from fastapi import HTTPException
    from helper_next.core import acmg_classification, acmg_classification_store

    database, sample, _, record, _, _ = prepared
    first = api.sample_variants('RUN', sample, limit=1, prepared=True)
    result = json.loads(first.body)
    row = result['items'][0]
    with store.connect(database) as db:
        sample_key = db.execute('SELECT sample_key FROM samples WHERE id=?', (sample,)).fetchone()[0]
    identity = dict(sample=sample_key, assembly='GRCh38', chromosome='1', position=row['position'],
                    reference=row['reference'], alternate=row['alternate'], transcript='TX1', gene='HGNC:1',
                    disease='MONDO:1', inheritance=['AUTOSOMAL_DOMINANT'])
    assessment = acmg_classification.combine([dict(code='PM3', strength='MODERATE')])
    acmg_classification_store.save(record['run_dir'], identity, 'synthetic', assessment)
    reopened = api.sample_variants('RUN', sample, limit=1, prepared=True)
    assert reopened.headers['X-Helper-Sample-View'] == 'hit'
    assert json.loads(reopened.body)['items'][0]['priority'] == row['priority']
    assert json.loads(reopened.body)['items'][0]['acmg_classifications'][0]['revision'] == 1
    install(tmp_path, monkeypatch, [at(1, ClinicalSignificance='Benign')])
    with pytest.raises(HTTPException) as error:
        api.sample_variants('RUN', sample, limit=1, prepared=True, cursor=result['next_cursor'])
    assert error.value.status_code == 409 and 'Reload the first page' in error.value.detail
    updated = api.sample_variants('RUN', sample, limit=1, prepared=True, variant_id=row['variant_id'])
    assert json.loads(updated.body)['clinvar_snapshot_id'] != result['clinvar_snapshot_id']


def test_background_prepares_sqlite_view_for_large_samples(prepared, monkeypatch):
    database, sample, _, record, _, _ = prepared
    monkeypatch.setattr(sample_variant_view, 'PAGED_SAMPLE_SIZE', 1)
    state = {}
    api.prepare_run_sample_tables(database, record, state, lambda: None, lambda: False)
    assert state['table_preparation']['status'] == 'complete'
    response = api.sample_variants('RUN', sample, limit=2, prepared=True, compact=True)
    assert response.headers['X-Helper-Sample-View'] == 'hit'
    payload = json.loads(response.body)
    assert len(payload['table']['items']) == 2 and payload['table']['next_cursor']


def test_variant_detail_reuses_priority_from_prepared_view(prepared, monkeypatch):
    _, sample, _, _, _, _ = prepared
    prepared_page = api.sample_variants('RUN', sample, limit=1, prepared=True)
    row = json.loads(prepared_page.body)['items'][0]
    monkeypatch.setattr(query, 'list_variants', lambda *args, **kwargs: pytest.fail('A prepared detail must reuse Priority'))
    detail = api.sample_variant_detail('RUN', sample, row['variant_id'])
    assert detail['priority']['normalized_score'] == row['priority']['normalized_score']
    assert detail['priority']['components'] == row['priority']['components']


@pytest.mark.parametrize('change', ['annotation', 'call', 'gnomad', 'interpretation', 'threshold', 'reference', 'clinvar'])
def test_changed_inputs_invalidate_saved_sample_table(prepared, tmp_path, monkeypatch, change):
    database, sample, _, record, builds, read = prepared
    assert read().headers['X-Helper-Sample-Cache'] == 'miss'
    if change in ('annotation', 'call'):
        with store.connect(database) as db:
            db.execute("UPDATE annotations SET impact='HIGH' WHERE variant_id=1" if change == 'annotation'
                       else 'UPDATE calls SET depth=depth+1')
    elif change in ('gnomad', 'interpretation', 'threshold'):
        filename = dict(gnomad=api.gnomad_frequency.cache_path(),
                        interpretation=api.acmg_classification_store.path(record['run_dir']),
                        threshold=acmg_population_preferences.path())[change]
        filename.parent.mkdir(parents=True, exist_ok=True)
        with sqlite3.connect(filename) as db:
            db.execute('CREATE TABLE cache_test_update(value)')
    elif change == 'reference':
        fasta = Path(record['run_config']['reference_fasta'])
        fasta.write_text(fasta.read_text().replace('AAAAAAAAAAAA', 'GAAAAAAAAAAA'))
    else:
        install(tmp_path, monkeypatch, [at(1, ClinicalSignificance='Benign')])
    assert read().headers['X-Helper-Sample-Cache'] == 'miss'
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample, sample]


def test_quality_report_arrival_and_replacement_refresh_table_warning(prepared, tmp_path):
    _, sample, _, _, builds, read = prepared
    before = read()
    assert before.headers['X-Helper-Sample-Cache'] == 'miss'
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    report = tmp_path / 'results/POSTPROCESSING/quality/S1.quality.tsv'
    report.parent.mkdir(parents=True)
    header = 'CHROM\tPOS\tID\tREF\tALT\tFILTER\tFT\n'
    report.write_text(header + '1\t1\tS1\tA\tG\tPASS\tQC_LOW_AF\n')
    updated = read()
    assert updated.headers['X-Helper-Sample-Cache'] == 'miss'
    rows = json.loads(updated.body)['table']['items']
    assert next(item for item in rows if item['variant_id'] == 1)['quality_flags'] == {
        'site': [], 'genotype': ['QC_LOW_AF'],
    }
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    report.write_text(header + '1\t1\tS1\tA\tG\tPASS\tPASS\n')
    passing = read()
    assert passing.headers['X-Helper-Sample-Cache'] == 'miss'
    rows = json.loads(passing.body)['table']['items']
    assert next(item for item in rows if item['variant_id'] == 1)['quality_flags'] == {
        'site': [], 'genotype': [],
    }
    assert builds == [sample, sample, sample]


def test_preparation_progress_does_not_invalidate_prepared_tables(prepared):
    database, sample, _, _, builds, read = prepared
    body = read().body
    with store.connect(database) as db:
        db.execute("UPDATE runs SET metadata_json=json_set(metadata_json,'$.priority_preparation.status','complete')")
    response = read()
    assert response.body == body and response.headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample]


def test_wal_source_edits_invalidate_without_a_main_file_change(prepared):
    _, sample, _, _, builds, read = prepared
    filename = api.gnomad_frequency.cache_path()
    filename.parent.mkdir(parents=True, exist_ok=True)
    writer = sqlite3.connect(filename)
    try:
        writer.execute('PRAGMA journal_mode=WAL')
        writer.execute('CREATE TABLE cache_test_update(value)')
        writer.commit()
        read()
        before = filename.stat().st_mtime_ns
        writer.execute('INSERT INTO cache_test_update VALUES (1)')
        writer.commit()
        assert filename.stat().st_mtime_ns == before
        assert read().headers['X-Helper-Sample-Cache'] == 'miss'
        assert builds == [sample, sample]
    finally:
        writer.close()


def test_changed_transcript_reference_invalidates_prepared_classifications(prepared, tmp_path):
    from helper_next.core import acmg_classification, acmg_automatic_store, acmg_pvs1_store
    database, sample, _, record, builds, read = prepared
    reference = tmp_path / 'transcript.json'
    reference.write_text('original transcript')
    identity = dict(sample='RUN-Q:S1', assembly='GRCh38', chromosome='1', position=1, reference='A', alternate='G',
                    gene='HGNC:1', disease='MONDO:1', transcript='TX.1', inheritance=['AUTOSOMAL_DOMINANT'])
    acmg_automatic_store.save(record['run_dir'], identity, 'signature',
        dict(identity=identity, assessment=acmg_classification.combine([])),
        dict(reference_files=acmg_pvs1_store.file_states([str(reference)])),
        acmg_automatic_store.source_revision('GRCh38', record, ['GENE1']),
        acmg_automatic_store.input_revisions(database, [1])[1])
    first = read()
    assert json.loads(first.body)['table']['items'][0]['acmg_classifications'] or any(
        item['acmg_classifications'] for item in json.loads(first.body)['table']['items'])
    reference.write_text('changed transcript')
    response = read()
    assert response.headers['X-Helper-Sample-Cache'] == 'miss'
    assert not any(item['acmg_classifications'] for item in json.loads(response.body)['table']['items'])
    assert builds == [sample, sample]


def test_sample_and_filter_requests_do_not_share_incorrect_rows(prepared):
    _, sample, other, _, builds, read = prepared
    read()
    filtered = read(gene='GENE2')
    assert filtered.headers['X-Helper-Sample-Cache'] == 'miss'
    assert all(row['gene'] == 'GENE2' for row in json.loads(filtered.body)['table']['items'])
    assert read().headers['X-Helper-Sample-Cache'] == 'miss'
    other_response = api.sample_variants('RUN', other, limit=200, load_all=True, compact=True)
    assert len(json.loads(other_response.body)['table']['items']) == 1
    assert builds == [sample, sample, sample, other]


def test_corrupt_and_unwritable_optional_tables_do_not_block_opening(prepared, tmp_path, monkeypatch):
    database, sample, _, _, builds, read = prepared
    expected = read().body
    filename = cache.path(database, sample)
    filename.write_bytes(filename.read_bytes() + b'corrupt body')
    assert read().body == expected and builds == [sample, sample]
    blocked = tmp_path / 'blocked'
    blocked.write_text('not a directory')
    monkeypatch.setattr(cache, 'path', lambda *args: blocked / 'table.json')
    response = read()
    assert response.body == expected and response.headers['X-Helper-Sample-Cache'] == 'bypass'


def test_temporary_source_errors_are_retried_instead_of_cached(prepared, monkeypatch):
    database, sample, _, _, builds, read = prepared
    original = api._build_sample_table
    def unavailable(*args, **kwargs):
        result = original(*args, **kwargs)
        result['clinvar_status'] = 'ERROR'
        return result
    monkeypatch.setattr(api, '_build_sample_table', unavailable)
    assert read().headers['X-Helper-Sample-Cache'] == 'bypass'
    assert not cache.path(database, sample).exists()
    monkeypatch.setattr(api, '_build_sample_table', original)
    assert read().headers['X-Helper-Sample-Cache'] == 'miss'
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample, sample]


def test_concurrent_opens_build_one_table(prepared, monkeypatch):
    _, sample, _, _, builds, read = prepared
    entered, release = threading.Event(), threading.Event()
    original = api._build_sample_table
    def blocked(*args, **kwargs):
        entered.set()
        assert release.wait(5)
        return original(*args, **kwargs)
    monkeypatch.setattr(api, '_build_sample_table', blocked)
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(read) for _ in range(4)]
        assert entered.wait(5)
        release.set()
        responses = [job.result(timeout=10) for job in jobs]
    assert builds == [sample]
    assert len({response.body for response in responses}) == 1
    assert sorted(response.headers['X-Helper-Sample-Cache'] for response in responses) == ['hit', 'hit', 'hit', 'miss']


def test_edit_during_computation_cannot_publish_an_obsolete_table(prepared, monkeypatch):
    database, sample, _, _, builds, read = prepared
    original = api._build_sample_table
    def edit(*args, **kwargs):
        result = original(*args, **kwargs)
        with store.connect(database) as db:
            db.execute('UPDATE calls SET depth=depth+1 WHERE variant_id=1')
        return result
    monkeypatch.setattr(api, '_build_sample_table', edit)
    assert read().headers['X-Helper-Sample-Cache'] == 'bypass'
    assert not cache.path(database, sample).exists()
    monkeypatch.setattr(api, '_build_sample_table', original)
    assert read().headers['X-Helper-Sample-Cache'] == 'miss'
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample, sample]


def test_run_preparation_warms_all_tables_before_readiness(prepared):
    database, sample, other, record, builds, read = prepared
    state, checkpoints = {}, []
    api.prepare_run_sample_tables(database, record, state, lambda: checkpoints.append(dict(state['table_preparation'])), lambda: False)
    assert state['phase'] == 'TABLES'
    assert state['table_preparation'] == dict(status='complete', attempted=2, total=2, last_sample_id=other)
    assert checkpoints[1]['last_sample_id'] == sample
    assert checkpoints[-1]['status'] == 'complete'
    assert builds == [sample, other]
    assert read(sort_by='priority', sort_direction='desc').headers['X-Helper-Sample-Cache'] == 'hit'
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
    assert builds == [sample, other]
    assert read(sort_by='priority', sort_direction='asc').headers['X-Helper-Sample-Cache'] == 'miss'


def test_stopped_table_preparation_resumes_using_finished_tables(prepared):
    database, sample, other, record, builds, read = prepared
    state = {}
    api.prepare_run_sample_tables(database, record, state, lambda: None, lambda: bool(builds))
    assert state['table_preparation'] == dict(status='interrupted', attempted=1, total=2, last_sample_id=sample)
    assert builds == [sample]
    api.prepare_run_sample_tables(database, record, state, lambda: None, lambda: False)
    assert state['table_preparation'] == dict(status='complete', attempted=2, total=2, last_sample_id=other)
    assert builds == [sample, other]
    assert read().headers['X-Helper-Sample-Cache'] == 'hit'
