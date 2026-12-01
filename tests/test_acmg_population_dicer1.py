"""Count-based PM2 exclusion survives cohort aggregation without a frequency."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_report as report, acmg_evidence_store as archive
from test_acmg_population import identity, outcomes, profile
from test_acmg_population_discrepancy import discrepant
from test_acmg_population_absence import isolated


CASES=json.loads((Path(__file__).parent/'fixtures/acmg_population/dicer1_count_exclusions_20261124.json').read_text())['cases']


def counts_case(exomes=2,genomes=2):
    data=discrepant(exomes/500000,genomes/500000,exome_faf=0,genome_faf=0)
    for row in data['data']['datasets'].values():
        row['populations']=[dict(id='nfe',ac=row['ac'],an=row['an'],af=row['af'])]
        row['coverage']=dict(available=True,adequate=True,mean=30,over_20=.95)
    source=profile()
    source['criteria']['PM2'].update(metric='AF_GLOBAL',maximum_population_ac=1,minimum_coverage=20)
    return data,source


@pytest.mark.parametrize('exomes,genomes,selected',[(2,2,'exomes'),(1,2,'genomes'),(2,1,'exomes')])
def test_cohort_count_exclusion_wins_even_when_af_is_below_rarity_threshold(exomes,genomes,selected):
    data,source=counts_case(exomes,genomes)
    original=copy.deepcopy(data)
    result=population.evaluate(identity(),data,source)
    row=outcomes(result)['PM2']
    assert row['status']=='NOT_MET' and row['value'] is None and row['dataset']==selected
    assert row['frequency_selection']['method']=='COHORT_RULE_CONDITION_EXCLUDES_PM2'
    condition=row['calculation']['failed_condition']
    assert condition==dict(name='maximum_population_ac',status='NOT_MET',metric='AC',operator='<=',threshold=1,
        value=2,population='nfe',ac=2,an=500000,observed_af=2/500000)
    assert row['calculation']['frequency_before_quality']['failed_condition']==condition
    assert row['calculation']['frequency_before_quality']['quality_checks_required_for_activation'] is False
    assert data==original and not result['criteria']
    assert archive.expand(archive.compact({'population_evidence':result}))=={'population_evidence':result}


def test_exact_count_boundary_still_allows_pm2_with_adequate_data():
    data,source=counts_case(1,1)
    result=population.evaluate(identity(),data,source)
    row=outcomes(result)['PM2']
    assert row['status']=='MET' and row['value']==1/500000
    assert 'failed_condition' not in row.get('calculation',{})
    assert [r['code'] for r in result['criteria']]==['PM2']


@pytest.mark.parametrize('change',[{'filters':['unknown_filter']},{'flags':['unknown_flag']},{'an':None},{'af':.9}])
def test_unreliable_cohort_cannot_supply_a_decisive_count_exclusion(change):
    data,source=counts_case(1,2)
    data['data']['datasets']['genomes'].update(change)
    row=outcomes(population.evaluate(identity(),data,source))['PM2']
    assert row['status']=='NOT_EVALUABLE'
    assert 'failed_condition' not in row.get('calculation',{})


def test_inconsistent_joint_counts_remain_blocking_before_count_aggregation():
    data,source=counts_case(2,2)
    data['data']['datasets']['joint'].update(ac=1,af=1/1000000)
    row=outcomes(population.evaluate(identity(),data,source))['PM2']
    assert row['status']=='NOT_EVALUABLE'


def test_count_aggregation_does_not_override_a_source_pinned_rule():
    data,source=counts_case(1,2)
    source['criteria']['PM2']['dataset_by_release']={'synthetic':'exomes'}
    row=outcomes(population.evaluate(identity(),data,source))['PM2']
    assert row['status']=='MET' and row['dataset']=='exomes'


@pytest.mark.parametrize('case',CASES,ids=lambda c:str(c['identity']['position']))
def test_public_dicer1_count_exclusions_are_reported_as_not_met(case):
    selected=case['identity'];packet=copy.deepcopy(case['packet'])
    original=copy.deepcopy(packet)
    result=population.evaluate(selected,packet,rules.select(selected))
    row=outcomes(result)['PM2']
    assert row['status']=='NOT_MET' and row['value'] is None
    assert row['calculation']['failed_condition']['threshold']==1
    assert row['calculation']['failed_condition']['value']>1
    assert row['calculation']['frequency_before_quality']['status']=='NOT_MET'
    assert row['calculation']['frequency_before_quality']['quality_checks_required_for_activation'] is False
    decisive=next(r for r in row['frequency_selection']['candidates'] if r['dataset']==row['dataset'])
    assert decisive['status']=='NOT_MET' and decisive['value'] is None
    filters = packet['data']['datasets'][row['dataset']]['filters']
    assert all(any(flag in warning for warning in result['warnings']) for flag in filters)
    assert 'AC=' in row['reason'] and 'massimo 1' in row['reason']
    assert not any(c['code']=='PM2' for c in result['criteria']) and packet==original
    variant=dict(reference_build=selected['assembly'],samples=[],**{k:selected[k] for k in ('chromosome','position','reference','alternate')})
    context={**selected,'gene_label':'DICER1','disease_label':'Public DICER1 context','transcripts':set(),
             'status':'SCENARIO_DISPONIBILE','note':''}
    rows=list(report.criterion_rows(variant,context,result,packet))
    exported=next(r for r in rows if r['criterio']=='PM2')
    assert exported['esito']=='NOT_MET' and 'maximum_population_ac' in exported['dati_confronto']
    assert exported['valore_confrontato'] is None and exported['ac']==row['ac'] and exported['an']==row['an']
    assert report.check_rows(rows)['status']=='PASS'
