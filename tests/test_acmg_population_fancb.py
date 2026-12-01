"""X-linked scope uses a source-bound projection, never changes clinical identity."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_report as report
from helper_next.core import acmg_evidence_store as archive
from helper_next.core.acmg_sources import SourceManager
from helper_variants import gnomad_frequency as gnomad, liftover
from test_acmg_population import outcomes
from test_acmg_population_absence import isolated


CASES = json.loads((Path(__file__).parent / 'fixtures/acmg_population/fancb_projection_20261124.json').read_text())['cases']
EXPECTED = {14868853: ('MET', 'SUPERSEDED', 'NOT_MET'),
            14868806: ('MET', 'SUPERSEDED', 'NOT_MET'),
            14862521: ('NOT_MET', 'NOT_MET', 'MET'),
            14877404: ('MET', 'SUPERSEDED', 'NOT_MET')}
ABSENT_POSITIONS = {14871346, 14883741, 14862210, 14868828, 14868829, 14868830}


@pytest.fixture
def projections(monkeypatch):
    cases = copy.deepcopy(CASES)
    cache = {'|'.join(map(str, gnomad._identity_allele(c['identity']))): c['projection'] for c in cases}
    monkeypatch.setattr(liftover, '_cached', lambda database, key: cache.get(key))
    return cases


def evaluate(case):
    identity = case['identity']
    packet = SourceManager().population(identity, attached=case['packet']['data'])
    return population.evaluate(identity, packet, rules.select(identity)), packet


@pytest.mark.parametrize('index', range(10), ids=lambda i: str(CASES[i]['identity']['position']))
def test_public_fancb_replay_preserves_original_identity_and_remaining_quality_guards(projections, index):
    case = projections[index]
    original = copy.deepcopy(case)
    result, packet = evaluate(case)
    position = case['identity']['position']
    expected = ('NOT_EVALUABLE', 'NOT_EVALUABLE', 'MET') if position in ABSENT_POSITIONS else EXPECTED[position]
    assert tuple(r['status'] for r in result['results']) == expected
    assert case == original and result['identity'] == case['identity']
    proof = result['source_summary']['scope_projection']
    assert proof['status'] == 'VERIFIED' and proof['source']['assembly'] == 'GRCh37'
    assert proof['target']['assembly'] == 'GRCh38' and proof['target']['chromosome'] == 'X'
    assert all('richiede un allele sul cromosoma X in GRCh38' not in r['reason'] for r in result['results'])
    if packet['data']['retrieval_status'] == 'NOT_FOUND':
        pm2 = outcomes(result)['PM2']
        assert pm2['route'] == 'COVERED_ABSENCE' and pm2['dataset'] == 'genomes'
        assert pm2['calculation']['coverage_fraction_advisory_datasets'] == ['genomes']
        assert any('Genomi' in note and 'riferimento 80%' in note for note in pm2['warnings'])
        assert all(pm2[k] is None for k in ('value', 'ac', 'an'))
    elif case['identity']['position'] == 14868806:
        assert outcomes(result)['BA1']['status'] == 'MET'
        assert 'InbreedingCoeff' in outcomes(result)['BA1']['reason']
    assert archive.expand(archive.compact({'population_evidence': result})) == {'population_evidence': result}
    variant = dict(reference_build='GRCh37', samples=[], **{k:case['identity'][k] for k in ('chromosome','position','reference','alternate')})
    context = {**case['identity'], 'gene_label':'FANCB', 'disease_label':'Public FANCB context',
               'transcripts':set(), 'status':'SCENARIO_DISPONIBILE', 'note':''}
    rows = list(report.criterion_rows(variant, context, result, packet))
    assert report.check_rows(rows)['status'] == 'PASS'
    assert all(r['genoma'] == 'GRCh37' and 'GRCh38 chrX:' in r['allele_interrogato'] for r in rows)
    assert all(json.loads(r['calcolo'])['scope_projection'] == proof for r in rows)


@pytest.mark.parametrize('change', [
    {'status':'ambiguous'}, {'source':{}}, {'target':{}},
    {'source':dict(CASES[2]['projection']['source'], position=14862522)},
    {'target':dict(CASES[2]['projection']['target'], position=14844400)},
    {'target':dict(CASES[2]['projection']['target'], reference_build='GRCh37')},
    {'target':dict(CASES[2]['projection']['target'], chromosome='1')},
])
def test_unverified_or_mismatching_projection_cannot_enable_x_linked_criteria(projections, change):
    case = projections[2]
    case['projection'].update(change)
    # Bypass SourceManager intentionally: a supplied GRCh38 packet is not proof.
    result = population.evaluate(case['identity'], case['packet'], rules.select(case['identity']))
    assert all(r['status'] == 'NOT_EVALUABLE' and 'proiezione allelica' in r['reason'] for r in result['results'])
    assert result['source_summary']['scope_projection']['status'] == 'NOT_VERIFIED'


def test_missing_projection_cannot_use_grch38_payload_alone(projections, monkeypatch):
    case = projections[2]
    monkeypatch.setattr(liftover, '_cached', lambda *a: None)
    result = population.evaluate(case['identity'], case['packet'], rules.select(case['identity']))
    assert not result['criteria'] and all(r['status'] == 'NOT_EVALUABLE' for r in result['results'])


@pytest.mark.parametrize('field,value', [('parser_version','old'), ('release','4.0'), ('dataset','other'), ('alternate','G')])
def test_projection_is_bound_to_exact_gnomad_payload(projections, field, value):
    case = projections[2]
    case['packet']['data'][field] = value
    result = population.evaluate(case['identity'], case['packet'], rules.select(case['identity']))
    assert not result['criteria'] and all(r['status'] == 'NOT_EVALUABLE' for r in result['results'])


@pytest.mark.parametrize('position,reference,par', [
    (10000,'C',False), (10000,'CC',True), (10001,'C',True),
    (2781479,'C',True), (2781480,'C',False),
    (155701382,'CC',True), (155701383,'C',True), (156030895,'C',True), (156030896,'C',False),
])
def test_par_uses_projected_coordinates_and_entire_reference_span(projections, position, reference, par):
    case = projections[2]
    case['projection']['target'].update(position=position, reference=reference)
    case['packet']['data'].update(position=position, reference=reference)
    scoped, proof, error = population._scope_identity(case['identity'], case['packet']['data'])
    assert error is None and proof['status'] == 'VERIFIED'
    reason = population._scope(scoped)
    assert ('pseudoautosomica' in (reason or '')) is par


def test_autosomal_context_on_x_stays_blocked(projections):
    case = projections[2]
    selected = {**case['identity'], 'inheritance':['AUTOSOMAL_RECESSIVE']}
    result = population.evaluate(selected, case['packet'], rules.select(selected))
    assert all(r['status'] == 'NOT_EVALUABLE' and 'autosoma' in r['reason'] for r in result['results'])
    assert 'scope_projection' not in result['source_summary']


def test_scope_projection_does_not_rebind_covered_absence_identity(projections):
    case = projections[3]
    result, packet = evaluate(case)
    original = case['identity']
    fact = packet['data']['covered_absence']
    assert fact['query_allele']['assembly'] == 'GRCh37'
    assert fact['query_allele']['position'] == original['position']
    target = result['source_summary']['scope_projection']['target']
    # A qualification for the target is invalid when evaluating the original.
    changed = copy.deepcopy(packet)
    changed['data']['covered_absence']['query_allele'] = target
    pm2 = outcomes(population.evaluate(original, changed, rules.select(original)))['PM2']
    assert pm2['status'] == 'NOT_EVALUABLE' and 'qualificazione' in pm2['reason']


def test_covered_absence_can_activate_after_scope_check_without_fabricating_an(projections):
    case = projections[3]
    # Synthetic high coverage exercises the same route without a fraction warning.
    region = case['packet']['data']['region_coverage']
    for row in region['datasets'].values():
        row.update(available=True, status='ADEQUATE', adequate=True, mean=35, mean_min=30, over_20_min=.95,
                   locus_status='ADEQUATE', fraction_bases_adequate=1,
                   positions_evaluated=row['positions_expected'])
    result, packet = evaluate(case)
    pm2 = outcomes(result)['PM2']
    assert pm2['status'] == 'MET' and pm2['route'] == 'COVERED_ABSENCE'
    assert all(pm2[k] is None for k in ('value','ac','an'))
    assert pm2['calculation']['normalization']['method'] == 'NCBI_CONTEXTUAL_VCF'
    assert packet['data']['covered_absence']['query_allele']['assembly'] == 'GRCh37'


def test_automatic_refresh_keeps_original_molecular_evidence_and_reuses_packet(projections, monkeypatch):
    from helper_next.core.acmg_population_automatic import PopulationReader
    case = projections[2]
    packet = SourceManager().population(case['identity'], attached=case['packet']['data'])
    reads = []
    monkeypatch.setattr(SourceManager, 'population', lambda *a, **k: reads.append(k) or packet)
    molecular = dict(identity=case['identity'], assessment=dict(criteria=[
        dict(code='PVS1', strength='VERY_STRONG', origin='PVS1_AUTO', molecular_evidence_id='unchanged')],
        requires_review=False, warnings=[]))
    original = copy.deepcopy(molecular)
    reader = PopulationReader()
    first = reader.apply(molecular)
    second = reader.apply(molecular)
    assert molecular == original and first['identity'] == case['identity']
    assert first['assessment']['criteria'][0] == original['assessment']['criteria'][0]
    assert [r['code'] for r in first['assessment']['criteria']] == ['PVS1', 'PM2']
    assert reads == [dict(fetch=False)]
    assert first['population']['evidence_id'] == second['population']['evidence_id']


@pytest.mark.parametrize('index,code', [(1,'BA1'), (2,'PM2')])
def test_browser_shows_verified_projection_and_transfers_criterion(projections, tmp_path, index, code):
    import os
    import shutil
    import subprocess
    if os.environ.get('HELPER_TEST_CLASSIFICATION_BROWSER') != '1':
        pytest.skip('Opt in to Chrome FANCB projection check')
    chrome = shutil.which('google-chrome')
    if not chrome:
        pytest.skip('Chrome unavailable')
    evaluated, _ = evaluate(projections[index])
    module = (Path(__file__).parents[1] / 'helper_next/src/helper_variants/web/static/acmg-population.js').as_uri()
    page = tmp_path / 'fancb.html'
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const result=RESULT, code=CODE;
      const assert=(v,m)=>{if(!v)throw Error(m);};
      try {
        let transferred;
        mountPopulationEvaluator(document.body,{code,selection:{},call:async()=>result,onApply:d=>{transferred=d;}});
        for(let n=0;n<200&&!document.querySelector('[data-population-criterion]');n++)await new Promise(r=>setTimeout(r,10));
        const text=document.body.textContent;
        assert(text.includes('Controllo X-linked e regioni pseudoautosomiche'),'Projection purpose is visible');
        const proof=result.source_summary.scope_projection;
        assert(text.includes('GRCh37 chrX:'+proof.source.position)&&text.includes('GRCh38 chrX:'+proof.target.position),'Both allele coordinates are visible');
        assert(text.includes('Coordinate originali conservate'),'Original identity is explained');
        const criterion=document.querySelector('[data-population-criterion="'+code+'"]');
        assert(criterion.textContent.includes('Soddisfatto'),'Recovered criterion is evaluable');
        const apply=document.querySelector('[data-population-apply]');
        assert(!apply.disabled,'Criterion can transfer');apply.click();
        assert(transferred.criteria.some(r=>r.code===code),'Recovered criterion transfers');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
    </script>'''.replace('MODULE',json.dumps(module)).replace('RESULT',json.dumps(evaluated)).replace('CODE',json.dumps(code)))
    result = subprocess.run([chrome,'--headless=new','--no-sandbox','--disable-gpu','--allow-file-access-from-files',
        f'--user-data-dir={tmp_path / "chrome"}','--virtual-time-budget=5000','--dump-dom',page.as_uri()],
        capture_output=True,text=True,timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-5000:]
