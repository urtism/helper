"""Numerical PM2 exclusion precedes coverage; benign coverage is advisory."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_report as report
from test_acmg_population import identity, outcomes, packet, profile
from test_acmg_population_absence import isolated


def public_ret():
    return json.loads((Path(__file__).parent / 'fixtures/acmg_population/ret_insertion_coverage_20261124.json').read_text())


@pytest.mark.parametrize('region', [[], ['lcr'], ['segdup']])
@pytest.mark.parametrize('af,expected,numerical', [(.1,'NOT_MET','NOT_MET'), (.000002,'NOT_EVALUABLE','MET')])
def test_pm2_common_vs_rare_at_identical_low_coverage(region, af, expected, numerical):
    data=packet(af,0)
    data['data']['variant_flags']=region
    data['data']['datasets']['joint']['coverage']=dict(available=True,adequate=False,mean=9.99,over_20=.786,
        minimum_mean=20,minimum_over_20=.8)
    original=copy.deepcopy(data)
    result=population.evaluate(identity(),data,profile())
    pm2=outcomes(result)['PM2']
    assert pm2['status']==expected
    phase=pm2['calculation']['frequency_before_quality']
    assert phase['status']==numerical and phase['value']==af
    assert phase['quality_checks_required_for_activation']==(numerical=='MET')
    if numerical=='MET':
        assert 'Soglia numerica PM2 soddisfatta' in pm2['reason'] and 'Copertura' in pm2['reason']
        if not region:
            assert 'minimo 10×' in pm2['reason']
    assert 'COPERTURA gnomAD' in pm2['reason'] and not any(r['code']=='PM2' for r in result['criteria'])
    assert data==original


@pytest.mark.parametrize('region', [[], ['lcr'], ['segdup']])
@pytest.mark.parametrize('faf,code', [(.09,'BA1'),(.002,'BS1')])
def test_benign_codes_keep_low_coverage_as_warning_with_unchanged_threshold(region, faf, code):
    data=packet(.1,faf)
    data['data']['variant_flags']=region
    data['data']['datasets']['joint']['coverage']=dict(available=True,adequate=False,mean=26,over_20=.78611475,
        minimum_mean=20,minimum_over_20=.8)
    result=population.evaluate(identity(),data,profile())
    row=outcomes(result)[code]
    assert row['status']=='MET' and row['value']==faf and '78,61%' in row['reason'] and 'almeno 80%' in row['reason']
    assert 'COPERTURA gnomAD' in result['criteria'][0]['note']
    assert result['evidence']['joint']['coverage']['minimum_over_20']==.8


@pytest.mark.parametrize('change',[{'filters':['unknown_filter']},{'flags':['unknown_flag']},{'an':None},
                                   {'af':.9},{'unreliable':True}])
def test_frequency_first_pm2_still_requires_trustworthy_observation(change):
    data=packet(.1,.09)
    data['data']['datasets']['joint'].update(change,coverage=dict(available=True,adequate=False))
    result=population.evaluate(identity(),data,profile())
    assert outcomes(result)['PM2']['status']=='NOT_EVALUABLE'
    assert not result['criteria']


def test_small_an_does_not_become_a_numerical_exclusion_without_adequate_counts():
    source=profile()
    source['criteria']['PM2']['minimum_an']=2000000
    data=packet(.1,.09)
    data['data']['datasets']['joint']['coverage']=dict(available=True,adequate=False)
    result=population.evaluate(identity(),data,source)
    assert outcomes(result)['PM2']['status']=='NOT_EVALUABLE'
    assert outcomes(result)['PM2']['calculation']['frequency_before_quality']['status']=='NOT_EVALUABLE'


def test_explicit_vcep_coverage_requirement_is_not_replaced_by_local_warning():
    data=packet(.1,.09)
    data['data']['datasets']['joint']['coverage']=dict(available=True,adequate=False,mean=26,over_20=.786,scope='site')
    source=profile()
    source['criteria']['BA1'].update(minimum_coverage=30,coverage_scope='site')
    result=population.evaluate(identity(),data,source)
    row=outcomes(result)['BA1']
    assert row['status']=='NOT_EVALUABLE' and 'richiesta dalla specifica' in row['reason']
    assert outcomes(result)['BS1']['status']=='MET'


def test_ret_insertion_uses_pass_genomes_warns_and_exports_the_actual_metrics():
    case=public_ret()
    before=copy.deepcopy(case['packet'])
    result=population.evaluate(case['identity'],case['packet'],rules.select(case['identity']))
    ba1,pm2=outcomes(result)['BA1'],outcomes(result)['PM2']
    assert ba1['status']=='MET' and ba1['dataset']=='genomes' and ba1['population']=='sas'
    assert ba1['value']==pytest.approx(.48810452) and (ba1['ac'],ba1['an'])==(2325,4602)
    assert outcomes(result)['BS1']['status']=='SUPERSEDED' and pm2['status']=='NOT_MET'
    assert pm2['metric']=='AF_GLOBAL' and pm2['value']==pytest.approx(52096/147244)
    phase=pm2['calculation']['frequency_before_quality']
    assert phase['quality_checks_required_for_activation'] is False
    assert '78,61%' in ba1['reason'] and 'REGIONE COMPLESSA' in ba1['reason']
    rejected=next(r for r in ba1['frequency_selection']['candidates'] if r['dataset']=='exomes')
    assert rejected['status']=='MET'
    assert any('EXOMES' in warning and 'InbreedingCoeff' in warning for warning in result['warnings'])
    assert result['evidence']['genomes']['coverage']['adequate'] is False and case['packet']==before
    context={**case['identity'],'gene_label':'RET','disease_label':'Public RET context','transcripts':set(),
             'status':'SCENARIO_DISPONIBILE','note':''}
    variant=dict(reference_build='GRCh37',samples=[],**{k:case['identity'][k] for k in ('chromosome','position','reference','alternate')})
    rows=list(report.criterion_rows(variant,context,result,case['packet']))
    exported=next(r for r in rows if r['criterio']=='PM2')
    assert exported['esito']=='NOT_MET' and json.loads(exported['calcolo'])['frequency_before_quality']['status']=='NOT_MET'
    assert report.check_rows(rows)['status']=='PASS'
