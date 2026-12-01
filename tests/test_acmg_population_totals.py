"""Total-AF PM2 policy, population warnings, provenance and VCEP isolation."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_preferences as preferences, acmg_population_report as report
from helper_next.core import acmg_evidence_store as archive
from helper_next.core.acmg_population_chart import build
from helper_next.core.acmg_population_totals import METHOD, WARNING_PREFIX
from test_acmg_population import identity, outcomes, packet, profile
from test_acmg_population_absence import isolated
from test_acmg_population_myh7 import identity as myh7_identity, packet as myh7_packet


def policy():
    source = profile()
    source['criteria']['PM2'].update(metric='AF_GLOBAL', population_selection=METHOD)
    return source


def totals(counts=((2, 1000000), (1, 100000), (3, 1100000))):
    data = packet(.000002, 0)
    original = data['data']['datasets']['joint']
    for name, (ac, an) in zip(('exomes', 'genomes', 'joint'), counts):
        source = copy.deepcopy(original)
        source.update(ac=ac, an=an, af=ac/an, populations=[], coverage=dict(available=True, adequate=True, mean=30, over_20=.99))
        data['data']['datasets'][name] = source
    return data


@pytest.mark.parametrize('counts,dataset', [
    (((2,1000000),(1,1000000),(3,2000000)), 'exomes'),
    (((1,1000000),(2,1000000),(3,2000000)), 'genomes'),
    (((1,1000000),(1,1000000),(2,1000000)), 'joint'),
])
def test_highest_total_retains_selected_counts_without_pooling(counts, dataset):
    data = totals(counts)
    before = copy.deepcopy(data)
    result = population.evaluate(identity(), data, policy())
    row = outcomes(result)['PM2']
    source = data['data']['datasets'][dataset]
    assert row['status']=='MET' and row['dataset']==dataset and row['population']=='total'
    assert (row['ac'],row['an'],row['value'])==(source['ac'],source['an'],source['af'])
    assert row['calculation']['method']==METHOD and row['frequency_selection']['selected_dataset']==dataset
    assert data==before and result['evidence']==data['data']['datasets']


def test_higher_total_above_threshold_prevents_pm2_even_if_other_totals_are_low():
    data = totals(((1,1000000),(2,100000),(3,1100000)))
    result = population.evaluate(identity(), data, policy())
    row = outcomes(result)['PM2']
    assert row['status']=='NOT_MET' and row['dataset']=='genomes' and row['value']==.00002


def test_ancestry_exceedance_warns_only_criterion_without_changing_total_decision():
    data = totals()
    data['data']['datasets']['exomes']['populations']=[dict(id='eas',ac=2,an=1000,af=.002)]
    result = population.evaluate(identity(), data, policy())
    row = outcomes(result)['PM2']
    assert row['status']=='NOT_MET'  # Highest total equals the strict synthetic threshold.
    data['data']['datasets']['genomes'].update(an=200000,af=.000005)
    result = population.evaluate(identity(), data, policy())
    row = outcomes(result)['PM2']
    assert row['status']=='MET' and any(w.startswith(WARNING_PREFIX) for w in row['warnings'])
    assert not outcomes(result)['BA1'].get('warnings')  # Ancestry warning belongs to PM2.
    assert 'EAS' in result['criteria'][0]['note']
    chart = build(result)
    exome = next(s for s in chart['datasets'] if s['id']=='exomes')
    assert exome['quality']['PM2']['status']=='PASS'
    point = next(p for p in chart['populations'] if p['id']=='eas')['values']['exomes']
    assert not point.get('quality')  # Threshold crossing is shown by position/color, not a quality warning.


def test_quality_exclusion_is_audited_and_joint_cannot_mask_inadequate_component():
    data=totals(((2,1000000),(1,200000),(3,1100000)))
    data['data']['datasets']['exomes']['coverage'].update(
        adequate=False, mean=9.99, over_20=.2, minimum_mean=20, minimum_over_20=.8)
    result=population.evaluate(identity(),data,{**policy(), 'policy_type':'LOCAL_STANDARD'})
    row=outcomes(result)['PM2']
    assert row['status']=='MET' and row['dataset']=='genomes'
    joint=next(c for c in row['frequency_selection']['candidates'] if c['dataset']=='joint')
    assert joint['status']=='NOT_EVALUABLE' and 'EXOMES NON VALUTABILI' in joint['reason']
    plotted = {source['id']: source['quality']['PM2'] for source in build(result)['datasets']}
    assert plotted['joint']['status'] == 'BLOCKED' and plotted['joint']['reason'] == joint['reason']
    assert plotted['genomes']['status'] == 'PASS'


@pytest.mark.parametrize('policy_type', ['LOCAL_STANDARD', 'LOCAL_OVERRIDE'])
def test_local_observed_pm2_warns_when_only_the_20x_fraction_is_low(policy_type):
    data = totals(((5, 1000000), (0, 200000), (5, 1200000)))
    datasets = data['data']['datasets']
    datasets['exomes']['coverage'].update(adequate=False, mean=65.2, over_20=.6313,
                                          minimum_mean=20, minimum_over_20=.8, scope='site')
    datasets['genomes'].update(presence='NOT_OBSERVED', ac=None, an=None, af=None, filters=None)
    datasets['genomes']['coverage']['scope'] = 'site'
    datasets['joint']['coverage'] = dict(available=True, adequate=False, method='ALL_COMPONENTS', scope='site',
        components={name: copy.deepcopy(datasets[name]['coverage']) for name in ('exomes', 'genomes')})
    before = copy.deepcopy(data)

    result = population.evaluate(identity(), data, {**policy(), 'policy_type': policy_type})
    pm2 = outcomes(result)['PM2']
    assert (pm2['status'], pm2['dataset'], pm2['ac'], pm2['an']) == ('MET', 'exomes', 5, 1000000)
    assert pm2['calculation']['coverage_fraction_advisory_datasets'] == ['exomes', 'joint']
    assert any('63,13%' in note and 'riferimento 80%' in note and 'non bloccante' in note for note in pm2['warnings'])
    assert any(row['code'] == 'PM2' and row['strength'] == 'SUPPORTING' for row in result['criteria'])
    plotted = {source['id']: source['quality']['PM2']['status'] for source in build(result)['datasets']}
    assert plotted == {'exomes': 'WARNING', 'genomes': 'BLOCKED', 'joint': 'WARNING'}
    assert result['evidence'] == before['data']['datasets'] and data == before


@pytest.mark.parametrize('ac, depth, minimum_coverage, absence_verified, expected', [
    (0, 10, None, False, 'NOT_EVALUABLE'), (0, 10, None, True, 'MET'),
    (5, 10, None, False, 'MET'), (5, 9.99, None, False, 'NOT_EVALUABLE'),
    (5, 15, 20, False, 'NOT_EVALUABLE'), (5, 26, 30, False, 'NOT_EVALUABLE'),
])
def test_local_depth_warning_preserves_absence_proof_and_explicit_depth(ac, depth, minimum_coverage, absence_verified, expected):
    data = packet(ac / 1000000, 0)
    row = data['data']['datasets']['joint']
    row['coverage'] = dict(available=True, adequate=False, mean=depth, over_20=.63,
                           minimum_mean=20, minimum_over_20=.8, scope='site')
    row.update(absence_evaluable=absence_verified, absence_source='all-sites' if absence_verified else None)
    source = {**policy(), 'policy_type': 'LOCAL_STANDARD'}
    if minimum_coverage is not None:
        source['criteria']['PM2'].update(minimum_coverage=minimum_coverage, coverage_scope='site')
    result = population.evaluate(identity(), data, source)
    pm2 = outcomes(result)['PM2']
    assert pm2['status'] == expected
    assert any(row['code'] == 'PM2' for row in result['criteria']) == (expected == 'MET')
    if expected == 'MET':
        assert any('63%' in note and 'non bloccante' in note for note in pm2['warnings'])
        assert any('Copertura non ottimale' in note for note in pm2['warnings'])


def test_optional_ancestry_table_errors_warn_but_keep_valid_totals():
    from helper_next.core.acmg_population_evaluability import build as checks
    data = totals(((2, 1000000), (1, 200000), (3, 1100000)))
    data['data']['release'] = '4.1.1'
    for row in data['data']['datasets'].values():
        row['populations'] = [dict(id='nfe'), dict(id='nfe')]
    result = population.evaluate(identity(), data, rules.standard(identity()))
    pm2 = outcomes(result)['PM2']
    assert pm2['status'] == 'MET' and pm2['dataset'] == 'genomes'
    assert any('tabella non valida o duplicata' in warning for warning in pm2['warnings'])
    assert checks(result)['PM2']['status'] == 'EVALUABLE'


def test_missing_totals_do_not_become_zero_and_incoherent_joint_counts_block():
    data=totals()
    for source in data['data']['datasets'].values():source.update(ac=None,an=None,af=None)
    assert outcomes(population.evaluate(identity(),data,policy()))['PM2']['status']=='NOT_EVALUABLE'
    data=totals();data['data']['datasets']['genomes'].update(ac=10,an=100000,af=.0001)
    assert outcomes(population.evaluate(identity(),data,policy()))['PM2']['status']=='NOT_EVALUABLE'


def test_explicit_myh7_ci_and_subpopulation_rules_remain_source_specific():
    context=myh7_identity();source=rules.select(context)
    assert source['criteria']['PM2']['metric']=='AF_UPPER95'
    result=population.evaluate(context,myh7_packet(1,20000),source)
    assert outcomes(result)['PM2']['status']=='NOT_MET'
    assert outcomes(result)['PM2']['calculation']['method']!=METHOD


def test_old_saved_local_thresholds_follow_new_policy_without_rewriting_history():
    context=identity();old=rules.standard(context)
    old['criteria']['PM2']=copy.deepcopy(rules.select(myh7_identity())['criteria']['PM2'])
    old['criteria']['PM2'].update(threshold=.00001,covered_absence_policy='helper-covered-absence-v1')
    old.update(policy_type='LOCAL_OVERRIDE',parameters={'local_override':{'base_source':'helper:population-local-standard-v1'}})
    preferences.save(context,old,0)
    before=preferences.path().read_bytes()
    current=rules.select(context)
    assert current['criteria']['PM2']['population_selection']==METHOD
    assert current['criteria']['PM2']['threshold']==.00001
    assert preferences.path().read_bytes()==before
    assert preferences.latest(context)['profile']['criteria']['PM2']['metric']=='AF_UPPER95'


def public_msh6():
    return json.loads((Path(__file__).parent/'fixtures/acmg_population/msh6_total_af_20261125.json').read_text())


def test_public_msh6_uses_exome_total_with_five_ancestry_warnings_and_report():
    case=public_msh6();context=case['identity']
    result=population.evaluate(context,case['packet'],rules.select(context))
    row=outcomes(result)['PM2']
    assert row['status']=='MET' and row['dataset']=='exomes'
    assert (row['ac'],row['an'])==(14,1461806) and row['value']==pytest.approx(14/1461806)
    facts=row['calculation']['population_exceedances']
    assert {(f['dataset'],f['population']) for f in facts}=={('exomes','amr'),('exomes','asj'),('exomes','eas'),('joint','eas'),('joint','asj')}
    assert archive.expand(archive.compact({'population_evidence':result}))=={'population_evidence':result}
    variant=dict(reference_build=context['assembly'],samples=[],**{k:context[k] for k in ('chromosome','position','reference','alternate')})
    selection={**context,'gene_label':'MSH6','disease_label':'Lynch','transcripts':set(),'status':'SCENARIO_DISPONIBILE','note':''}
    rows=list(report.criterion_rows(variant,selection,result,case['packet']))
    exported=next(r for r in rows if r['criterio']=='PM2')
    assert exported['esito']=='MET' and 'SOTTOPOPOLAZIONE' in exported['motivo']
    assert json.loads(exported['calcolo'])['population_exceedances']==facts
    assert report.check_rows(rows)['status']=='PASS'
