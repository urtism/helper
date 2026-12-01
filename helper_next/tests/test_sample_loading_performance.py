"""Stable ACMG input digests and lossless compact sample tables."""
import asyncio
import copy
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sqlite3
from threading import Barrier

from fastapi import FastAPI
import httpx
import pytest

from helper_next.api import variants as api
from helper_next.core import acmg_automatic_store as automatic
from helper_next.core import acmg_input_revision_cache as cache
from helper_next.core import acmg_population_rules, acmg_work_queue
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_variants import gnomad_frequency, run_evidence
from helper_variants.table_transport import compact_table
from test_gnomad_frequency import official
from test_sample_priority_loading import run_loading_js
from test_variant_detail_optimization import local_entry
from test_variant_query import query_store


@pytest.fixture(autouse=True)
def isolate_revision_cache():
    cache._cache.cache_clear()
    cache._input_stamp.cache_clear()
    yield
    cache._cache.cache_clear()
    cache._input_stamp.cache_clear()


def test_input_digests_are_reused_for_overlapping_samples_and_after_restart(tmp_path):
    database, *_ = query_store(tmp_path)
    calls = []
    def calculate(database, ids):
        calls.append(ids)
        return automatic._calculate_input_revisions(database, ids)
    expected = automatic._calculate_input_revisions(database, [1, 2, 3])
    assert cache.revisions(database, [1, 2], calculate) == {key: expected[key] for key in (1, 2)}
    assert cache.revisions(database, [2, 3], calculate) == {key: expected[key] for key in (2, 3)}
    assert calls == [[1, 2], [3]]
    cache._cache.cache_clear()  # Simulate a new server process.
    assert cache.revisions(database, [1, 2, 3], calculate) == expected
    assert calls == [[1, 2], [3]]


@pytest.mark.parametrize('with_queue', [False, True])
def test_input_receipts_invalidate_for_in_place_wal_edits(tmp_path, with_queue):
    database, *_ = query_store(tmp_path)
    if with_queue:
        with acmg_work_queue.connect(database) as queue:
            queue.initialize('local-sources')
    with sqlite3.connect(database) as writer:
        writer.execute('PRAGMA journal_mode=WAL')
        before = automatic.input_revisions(database, [1, 2])
        cache._cache.cache_clear()
        writer.execute("UPDATE annotations SET hgvsc='changed' WHERE variant_id=1")
        writer.commit()
        after = automatic.input_revisions(database, [1, 2])
        assert after == automatic._calculate_input_revisions(database, [1, 2])
        assert before[1] != after[1] and before[2] == after[2]


def test_progress_and_queue_acknowledgements_keep_input_digests(tmp_path):
    database, *_ = query_store(tmp_path)
    calls = []
    def calculate(database, ids):
        calls.append(ids)
        return automatic._calculate_input_revisions(database, ids)
    with acmg_work_queue.connect(database) as queue:
        queue.initialize('local-sources')
        queue.build(lambda: False)
        initial = cache.revisions(database, [1, 2], calculate)
        queue.acknowledge([(row, 0) for row in queue.next_batch()])
        run_evidence._save(database, {'phase': 'ACMG', 'attempted': 6})
        assert cache.revisions(database, [1], calculate)[1] == initial[1]
    cache._cache.cache_clear()
    cache._input_stamp.cache_clear()
    assert cache.revisions(database, [1, 2], calculate) == initial
    assert calls == [[1, 2]]


@pytest.mark.parametrize('with_queue', [False, True])
def test_concurrent_sample_requests_share_one_input_hash_pass(tmp_path, with_queue):
    database, *_ = query_store(tmp_path)
    if with_queue:
        with acmg_work_queue.connect(database) as queue:
            queue.initialize('local-sources')
    start, calls = Barrier(4), []
    def calculate(database, ids):
        calls.append(ids)
        return automatic._calculate_input_revisions(database, ids)
    def read(_):
        start.wait(timeout=5)
        return cache.revisions(database, [1, 2], calculate)
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(read, range(4)))
    assert results == [results[0]] * 4 and calls == [[1, 2]]


@pytest.mark.parametrize('with_queue', [False, True])
def test_index_edit_during_hashing_cannot_publish_old_digests(tmp_path, with_queue):
    database, *_ = query_store(tmp_path)
    if with_queue:
        with acmg_work_queue.connect(database) as queue:
            queue.initialize('local-sources')
    calls = []
    def calculate(database, ids):
        result = automatic._calculate_input_revisions(database, ids)
        calls.append(ids)
        if len(calls) == 1:
            with sqlite3.connect(database) as db:
                db.execute("UPDATE annotations SET hgvsc='edited while reading' WHERE variant_id=1")
        return result
    result = cache.revisions(database, [1, 2], calculate)
    assert result == automatic._calculate_input_revisions(database, [1, 2])
    assert calls == [[1, 2], [1, 2]]


def test_corrupt_or_unwritable_optional_receipts_do_not_block_loading(tmp_path, monkeypatch):
    database, *_ = query_store(tmp_path)
    path = Path(str(database.resolve()) + '.acmg-inputs.json')
    path.write_text('broken cache')
    def denied(*args, **kwargs):
        raise PermissionError('read-only run')
    monkeypatch.setattr(cache.tempfile, 'NamedTemporaryFile', denied)
    assert automatic.input_revisions(database, [1, 2]) == automatic._calculate_input_revisions(database, [1, 2])


def test_compact_table_roundtrips_in_browser_without_shared_mutable_filters():
    annotation = dict(gene='GENE', consequence='stop_gained', compound=True, parental_compound=False,
                      population_frequencies={'MAX_AF': .001, 'gnomAD_AF': '.001'})
    provenance = dict(source='ClinVar Local', snapshot='fixed', source_url='https://example.test/' + 'x' * 2000)
    full = dict(items=[dict(variant_id=variant, priority={'normalized_score': variant},
        filter_data=dict(annotations=[copy.deepcopy(annotation) for _ in range(40)], family_carriers=[1, 2]),
        clinvar_evidence=dict(provenance=copy.deepcopy(provenance), classifications=['Pathogenic']),
        acmg_classifications=[dict(classification='LIKELY_PATHOGENIC', inheritance=['AD'])]) for variant in (1, 2)],
        next_cursor=None, clinvar_snapshot_id='fixed')
    before = copy.deepcopy(full)
    wire = compact_table(full)
    assert full == before and len(wire['shared']) == 4
    assert len(json.dumps(wire)) < len(json.dumps(full)) / 4
    run_loading_js('const expected=' + json.dumps(full) + '; const wire=' + json.dumps(wire) + r''';
      const restored=viewer.expandVariantTable(wire);
      assert.deepEqual(restored,expected);
      assert.strictEqual(viewer.expandVariantTable(expected),expected);
      restored.items[0].filter_data.annotations[0].population_frequencies.MAX_AF=1;
      assert.equal(restored.items[1].filter_data.annotations[0].population_frequencies.MAX_AF,.001);
      wire.table.items[0].filter_data.annotations[0]=999;
      assert.throws(()=>viewer.expandVariantTable(wire),/Invalid compact variant table/);
    ''')


def test_compact_table_shares_repeated_priority_without_linking_browser_rows():
    priority = dict(normalized_score=42, components=[dict(key='component-' + str(i),
        score=5, reason='Explanation ' * 40) for i in range(8)])
    full = dict(items=[dict(variant_id=i, priority=copy.deepcopy(priority)) for i in range(100)])
    wire = compact_table(full)
    assert len(wire['shared']) == 1
    assert len(json.dumps(wire)) < len(json.dumps(full)) / 10
    run_loading_js('const priority=' + json.dumps(priority) + '; const wire=' + json.dumps(wire) + r''';
      const full={items:Array.from({length:100},(_,variant_id)=>({variant_id,priority:structuredClone(priority)}))};
      const restored=viewer.expandVariantTable(wire);
      assert.deepEqual(restored,full);
      restored.items[0].priority.components[0].score=0;
      assert.equal(restored.items[1].priority.components[0].score,5);
      wire.table.items[0].priority=-1;
      assert.throws(()=>viewer.expandVariantTable(wire),/Invalid compact variant table/);
    ''')


def test_acmg_table_reads_frequencies_and_policies_in_batches(tmp_path, monkeypatch):
    identities = [dict(sample='S', assembly='GRCh38', chromosome='1', position=i,
        reference='A', alternate='G', gene='HGNC:1', disease='MONDO:1',
        inheritance=['AUTOSOMAL_DOMINANT']) for i in (1, 2, 3)]
    rows = []
    for identity in identities[:2]:
        allele = tuple(identity[key] for key in ('assembly', 'chromosome', 'position', 'reference', 'alternate'))
        variant = copy.deepcopy(official()['data']['v0_all'])
        variant.update(variant_id=f"1-{identity['position']}-A-G", chrom='1', pos=identity['position'], ref='A', alt='G')
        parsed = gnomad_frequency._parse_response({'data': {'variant': variant}},
            gnomad_frequency.DATASETS['GRCh38'], allele, 'fixture')
        rows.append((gnomad_frequency.cache_key(*allele), parsed))
    gnomad_frequency._store_many(gnomad_frequency.cache_path(), rows)
    expected = [PopulationReader().evaluate(identity) for identity in identities]
    reads, policies = [], []
    read_many, select = gnomad_frequency._cached_many, acmg_population_rules.select
    def counted(database, keys, **kwargs):
        reads.append(list(keys))
        return read_many(database, reads[-1], **kwargs)
    def selected(identity):
        policies.append(identity)
        return select(identity)
    def unexpected(*args, **kwargs):
        pytest.fail('Table batches must not open a frequency connection for each allele, including cache misses')
    monkeypatch.setattr(gnomad_frequency, '_cached_many', counted)
    monkeypatch.setattr(gnomad_frequency, '_cached', unexpected)
    monkeypatch.setattr(acmg_population_rules, 'select', selected)
    reader = PopulationReader(identities + identities[:1])
    raw_before = copy.deepcopy(reader._raw)
    actual = [reader.evaluate(identity) for identity in identities]
    assert actual == expected
    assert len(reads) == 1 and len(reads[0]) == 3
    assert len(policies) == 1
    assert reader._raw == raw_before
    # Returned audit evidence remains independent of the shared batch input.
    evidence = next(row for row in actual[0]['evidence'].values() if row.get('populations'))
    evidence['populations'][0]['ac'] = 999999
    assert reader.evaluate(identities[0]) == expected[0]
    assert reader._raw == raw_before
    # A new request reselects the current policy and rereads the cache.
    PopulationReader(identities).evaluate(identities[0])
    assert len(reads) == len(policies) == 2


def test_http_compact_table_is_opt_in_and_preserves_full_sample_data(tmp_path, monkeypatch):
    _, sample, *_ = local_entry(tmp_path, monkeypatch)
    app = FastAPI()
    app.include_router(api.router)
    async def check():
        async with httpx.AsyncClient(transport=httpx.ASGITransport(app), base_url='http://test') as client:
            path = f'/api/variants/runs/RUN/samples/{sample}/variants?load_all=true'
            full = await client.get(path)
            compact = await client.get(path + '&compact=true')
            assert full.status_code == compact.status_code == 200
            assert 'format' not in full.json()
            run_loading_js('const full=' + json.dumps(full.json()) + '; const wire=' + json.dumps(compact.json()) +
                           '; assert.deepEqual(viewer.expandVariantTable(wire),full);')
    asyncio.run(check())
