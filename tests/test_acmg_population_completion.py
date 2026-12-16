"""Independent source cutoffs and fail-closed cases for the completed inventory.

Population counts are synthetic. Source snapshots and publication proofs are
real; these tests verify implementation, not clinical validation of variants.
"""
import copy
import gzip
import json
from pathlib import Path

import pytest
from fastapi import HTTPException

from helper_next.core import acmg_evaluation
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_import as importer
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population_statistics as statistics
from helper_next.core.acmg_context import inheritance_modes
from helper_next.core.acmg_population_publications import verify
from helper_next.api import acmg_calculator as api
from helper_next.core.acmg_population_automatic import PopulationReader
from test_acmg_population import identity, outcomes
from test_acmg_population_myh7 import packet, joint


ARTIFACT = json.loads((rules.RESOURCES / 'acmg_population_vcep_profiles.json').read_text())
PROFILES = ARTIFACT['profiles']
FIXTURES = Path(__file__).parent / 'fixtures/acmg_population'


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.delenv('HELPER_ACMG_POPULATION_RULES', raising=False)
    monkeypatch.setenv('HELPER_ACMG_POPULATION_PREFERENCES_DB', str(tmp_path / 'thresholds.sqlite'))
    monkeypatch.setenv('HELPER_ACMG_EVIDENCE_DB', str(tmp_path / 'evidence.sqlite'))


def source(namespace, mode=None):
    return copy.deepcopy(next(p for p in PROFILES if p['parameters']['cspec_id'] == namespace
                             and (mode is None or p['inheritance'] == mode)))


def context(profile):
    selected = identity(profile['inheritance'])
    selected.update(gene=profile['gene'], disease=profile['disease'])
    if profile['inheritance'].startswith('X_LINKED'):
        selected.update(chromosome='X', position=10000000)
    return selected


def evaluation(namespace, data, *, cleared=False, mode=None):
    profile = source(namespace, mode)
    selected = context(profile)
    review = dict(key=reviews.review_key(selected, profile), state='CLEARED', reference='Synthetic test review',
                  note='Conditions supplied by this synthetic test') if cleared else None
    return population.evaluate(selected, data, profile, founder_review=review)


@pytest.mark.parametrize('profile', PROFILES, ids=lambda p:p['id'])
def test_every_profile_selects_only_its_exact_context_and_blocks_unverified_release(profile):
    selected = context(profile)
    actual = rules.select(selected)
    assert actual == profile
    assert rules.policy_summary(selected, actual)['panel_name'] != 'VCEP'
    wrong = rules.select({**selected, 'disease':'MONDO:99999999'})
    assert wrong['policy_type'] == 'LOCAL_STANDARD' and 'BA1' not in wrong['criteria']
    data = packet(10000, 100000, faf=.09)
    data['data']['release'] = 'unreviewed'
    assert not population.evaluate(selected, data, actual)['criteria']
    data['data']['release'] = profile['gnomad_releases'][0]
    joint(data)['filters'] = ['FAIL']
    assert not population.evaluate(selected, data, actual)['criteria']


def test_all_130_catalog_rulesets_rebuild_from_official_downloads():
    payload = json.loads(gzip.decompress((FIXTURES / 'cspec_20261119.json.gz').read_bytes()))
    actual = importer.catalog(payload['summary'], payload['documents'], '2026-11-19')
    expected = json.loads((rules.RESOURCES / 'acmg_population_vcep_catalog.json').read_text())
    assert actual == expected


@pytest.mark.parametrize('namespace', ['GN081','GN084','GN090','GN112','GN024','GN036'])
def test_reopened_json_uses_a_verified_published_version(namespace):
    catalog = json.loads((rules.RESOURCES / 'acmg_population_vcep_catalog.json').read_text())
    entry = next(e for e in catalog['entries'] if e['id'] == namespace)
    assert not entry['released']
    folder = FIXTURES / 'published_cspec'
    html = gzip.decompress((folder / f"{namespace}-{entry['version']}.html.gz").read_bytes())
    history = gzip.decompress((folder / f'{namespace}-versions.html.gz').read_bytes())
    proof = verify(entry, html, history)
    assert source(namespace)['parameters']['publication'] == proof
    with pytest.raises(ValueError):
        verify(entry, html.replace(b'gnomAD', b'INVALID_SOURCE'), history)
    with pytest.raises(ValueError):
        verify(entry, html, history.replace(entry['doi'].encode(), b'INVALID_DOI'))


@pytest.mark.parametrize('ac,an,expected', [
    (1,100000,5.0001250029167596e-10), (5,100000,3.830302874453562e-6),
    (100,100000,.00065719165626790168), (1000,100000,.0088217094157484778),
    (500000,1000000,.49805421190964522),
])
def test_9999_percent_lower_endpoint_against_independent_r_qbeta(ac, an, expected):
    # R qbeta(0.00005, ac, an-ac+1): two-sided 99.99% lower endpoint.
    assert statistics.binomial_lower(ac,an,.99995) == pytest.approx(expected, rel=1e-8, abs=2e-15)


@pytest.mark.parametrize('args', [(True,100000,.99995),(1.,100000,.99995),(1,0,.99995),(1,100,True),(1,100,float('nan'))])
def test_lower_bound_rejects_invalid_values_even_after_caching(args):
    statistics.binomial_lower(1,100000,.99995)
    with pytest.raises(ValueError):statistics.binomial_lower(*args)


def test_tp53_global_and_conditional_ancestry_thresholds_and_chip_gate():
    assert outcomes(evaluation('GN009',packet(1,25000)))['PM2']['status'] == 'MET'
    assert outcomes(evaluation('GN009',packet(2,25000)))['PM2']['status'] == 'NOT_MET'
    data=packet(0,200000,others={'asj':(1,1000)})
    assert outcomes(evaluation('GN009',data))['PM2']['status'] == 'MET'
    high=packet(1000,100000,faf=.001)
    assert outcomes(evaluation('GN009',high))['BA1']['status'] == 'NOT_EVALUABLE'
    assert outcomes(evaluation('GN009',high,cleared=True))['BA1']['status'] == 'MET'
    high['data']['datasets']['joint']['grpmax_faf95_population']='mid'
    # The official MID maximum is excluded; recompute eligible groups, retaining source data.
    evaluated=evaluation('GN009',high,cleared=True)
    assert outcomes(evaluated)['BA1']['population'] != 'mid'
    assert evaluated['evidence']['joint']['grpmax_faf95_population']=='mid'


def test_cdh1_uses_9999_ci_and_gene_coverage_not_site_coverage():
    data=packet(1000,100000,faf=0)
    row=outcomes(evaluation('GN007',data))['BA1']
    assert row['status']=='MET' and row['metric']=='AF_LOWER_CI'
    assert row['value']==pytest.approx(.0088217094157484778)
    assert row['calculation']['direction']=='LOWER'
    rare=packet(1,1000000)
    joint(rare)['coverage']={'adequate':True,'mean':30,'scope':'site'}
    assert outcomes(evaluation('GN007',rare))['PM2']['status']=='NOT_EVALUABLE'
    joint(rare)['coverage']['scope']='gene'
    assert outcomes(evaluation('GN007',rare))['PM2']['status']=='MET'
    joint(rare)['coverage']['mean']=float('inf')
    with pytest.raises(ValueError):evaluation('GN007',rare)  # Non-finite source evidence cannot be archived as JSON.


def test_apc_requires_real_non_cancer_dataset_and_review_before_any_transfer():
    data=packet(1,1000000)
    assert not evaluation('GN089',data)['criteria']
    data['data']['release']='2.1.1'
    data['data']['datasets']['exomes']=copy.deepcopy(joint(data))
    assert outcomes(evaluation('GN089',data,cleared=True))['PM2']['status']=='NOT_EVALUABLE'
    data['data']['datasets']['exomes']['subset']='non_cancer'
    assert outcomes(evaluation('GN089',data))['PM2']['status']=='NOT_EVALUABLE'
    evaluated=evaluation('GN089',data,cleared=True)
    row=outcomes(evaluated)['PM2']
    assert evaluated['dataset']=='exomes' and all(route['dataset']=='exomes' for route in row['alternative_results'])
    assert row['status']=='MET' and row['dataset']=='exomes'
    assert row['threshold']==.00001 and row['operator']=='<'


def test_ctla4_counts_are_global_and_missing_faf_uses_explicit_raw_fallback():
    data=packet(2,200000,faf=.00000111,others={'afr':(1,200000)})
    result=outcomes(evaluation('GN122',data))
    assert result['BA1']['status']=='NOT_EVALUABLE'  # Global AC=3, minimum 5.
    assert result['BS1']['status']=='MET'           # Global AC=3, minimum 3.
    joint(data)['grpmax_faf95']=None
    result=outcomes(evaluation('GN122',data))
    assert result['BS1']['status']=='MET' and result['BS1']['metric']=='AF_POPMAX'
    assert result['BS1']['faf_source']=='SOURCE_SPECIFIED_RAW_AF_FALLBACK'
    assert source('GN122')['criteria']['PM2']['threshold']==.000000143


def test_hht_alternative_strength_and_count_routes_never_double_count():
    data=packet(10,10000,faf=.0009)
    row=outcomes(evaluation('GN135',data))['BS1']
    assert row['status']=='MET' and row['strength']=='SUPPORTING'
    joint(data)['ac_hom']=2
    row=outcomes(evaluation('GN135',data))['BS1']
    assert row['status']=='MET' and row['strength']=='STRONG'
    assert len([r for r in evaluation('GN135',data)['criteria'] if r['code']=='BS1'])==1
    assert outcomes(evaluation('GN135',packet(5,2000)))['PM2']['status']=='MET'
    assert outcomes(evaluation('GN135',packet(6,2000)))['PM2']['status']=='NOT_MET'


def test_lgmd_raw_count_1_2_vs_upper_ci_3_and_conservative_ties():
    row=outcomes(evaluation('GN180',packet(2,25000)))['PM2']
    assert row['status']=='MET' and row['calculation']['comparison_metric']=='AF'
    row=outcomes(evaluation('GN180',packet(3,37500)))['PM2']
    assert row['status']=='NOT_MET' and row['calculation']['confidence']==.975
    row=outcomes(evaluation('GN180',packet(2,25000,others={'eas':(3,37500)})))['PM2']
    assert row['status']=='NOT_MET' and row['population']=='eas'


def sex_packet(female_ac=1,male_ac=0):
    data=packet(female_ac+male_ac,200000)
    row=joint(data)
    row['ac_hemi']=male_ac
    sex_rows=[]
    for group in list(row['populations']):
        for sex,ac,an in [('XX',female_ac if group['id']=='nfe' else 0,120000),
                          ('XY',male_ac if group['id']=='nfe' else 0,80000)]:
            sex_rows.append(dict(id=group['id']+'_'+sex,ac=ac,an=an,af=ac/an,ac_hom=0,ac_hemi=ac if sex=='XY' else 0))
    for sex,ac in [('XX',female_ac),('XY',male_ac)]:
        an=sum(g['an'] for g in sex_rows if g['id'].endswith('_'+sex))
        sex_rows.append(dict(id=sex,ac=ac,an=an,af=ac/an,ac_hom=0,ac_hemi=ac if sex=='XY' else 0))
    row['populations']+=sex_rows
    row['coverage']={'adequate':True}
    return data


def test_male_only_thresholds_do_not_use_total_af_or_female_count():
    data=sex_packet(female_ac=100,male_ac=0)
    row=outcomes(evaluation('GN126',data))['PM2']
    assert row['status']=='MET' and row['sex']=='XY' and row['value']==0
    assert joint(data)['ac']==100  # Parent source was not mutated.
    data=sex_packet(female_ac=1,male_ac=1)
    assert outcomes(evaluation('GN080',data))['PM2']['status']=='NOT_MET'
    data=sex_packet(female_ac=1,male_ac=0)
    assert outcomes(evaluation('GN080',data))['PM2']['status']=='MET'
    joint(data)['coverage']={}
    assert outcomes(evaluation('GN080',data))['PM2']['status']=='NOT_EVALUABLE'
    joint(data)['populations']=[g for g in joint(data)['populations'] if g['id']!='XY']
    assert outcomes(evaluation('GN080',data))['PM2']['status']=='NOT_EVALUABLE'


def test_pm2_uses_measured_combined_counts_when_sex_strata_are_missing():
    from helper_next.core.acmg_population_evaluability import build
    from helper_next.core.acmg_population_absence import LOCAL_POLICY_SOURCE

    data = packet(1, 1_000_000)
    joint(data)["coverage"] = {"adequate": True}
    result = evaluation("GN126", data)
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET" and row["value"] == 1e-6
    assert row["calculation"]["fallback_from"] == "sex_specific"
    assert row["calculation"]["requested_sex"] == "XY"
    assert row["ac"] == 1 and row["an"] == 1_000_000
    assert any("XX + XY" in warning for warning in row["warnings"])
    assert result["criteria"][0]["source"] == LOCAL_POLICY_SOURCE
    assert build(result)["PM2"]["datasets"]["joint"]["status"] == "WARNING"
    assert outcomes(result)["BA1"]["status"] == "NOT_EVALUABLE"


def test_pm2_sex_fallback_keeps_a_known_observation_above_the_sex_threshold():
    data = sex_packet(female_ac=0, male_ac=5)
    joint(data)["populations"] = [group for group in joint(data)["populations"] if group["id"] != "XX"]
    assert next(group["af"] for group in joint(data)["populations"] if group["id"] == "nfe") < 5e-5
    row = outcomes(evaluation("GN106", data))["PM2"]
    assert row["status"] == "NOT_MET"
    assert row["calculation"].get("fallback_from") is None


def test_pm2_marks_inconsistent_sex_strata_as_blocking():
    from helper_next.core.acmg_population_evaluability import build

    data = sex_packet()
    next(group for group in joint(data)["populations"] if group["id"] == "XY")["an"] += 100
    result = evaluation("GN126", data)
    row = outcomes(result)["PM2"]
    assert row["status"] == "NOT_EVALUABLE"
    assert row["calculation"].get("fallback_from") is None
    assert "non coerenti" in build(result)["PM2"]["blocking_reason"]


def test_pm2_combined_positive_count_does_not_establish_a_male_observation():
    from helper_next.core.acmg_population_evaluability import build

    result = evaluation("GN080", packet(1, 1_000_000))
    row = outcomes(result)["PM2"]
    assert row["status"] == "NOT_EVALUABLE" and row["ac"] == 1
    assert "XX + XY" in row["warnings"][0]
    check = build(result)["PM2"]
    assert "blocking_reason" not in check
    assert next(step for step in check["steps"] if step["id"] == check["blocked_at"])["status"] == "WARNING"


def test_pm2_can_use_qualified_all_cohort_absence_for_a_sex_rule():
    from helper_next.core.acmg_sources import SourceManager
    from helper_variants import gnomad_frequency as gnomad

    profile = source("GN080")
    selected = context(profile)
    allele = gnomad._identity_allele(selected)
    raw = gnomad._parse_response({"data": {"variant": None}}, gnomad.DATASETS["GRCh38"], allele, None)
    region = gnomad._region_coverage_context(allele)
    gnomad._apply_region_coverage(region, {"genome": [{"pos": allele[2], "mean": 25, "over_20": .95}]})
    raw["region_coverage"] = region
    row = outcomes(population.evaluate(selected, SourceManager().population(selected, attached=raw), profile))["PM2"]
    assert row["status"] == "MET" and row["route"] == "COVERED_ABSENCE"
    assert row["ac"] is None and row["an"] is None and row["calculation"]["comparison_af"] == 0
    assert row["calculation"]["fallback_from"] == "sex_specific"


def test_combined_genotype_route_requires_consistent_measured_counts():
    data=packet(10,200000)
    joint(data)['ac_hemi']=10
    assert outcomes(evaluation('GN027',data))['BA1']['status']=='MET'
    joint(data)['ac_hemi']=None
    assert outcomes(evaluation('GN027',data))['BA1']['status']=='NOT_EVALUABLE'
    joint(data)['ac_hemi']=100
    assert outcomes(evaluation('GN027',data))['BA1']['status']=='NOT_EVALUABLE'


def test_combined_genotype_limit_cannot_hide_a_conflicting_dataset_observation():
    data=packet(10,1000000,faf=0)
    joint(data)['ac_hemi']=1
    data['data']['datasets']['genomes']={**copy.deepcopy(joint(data)),'ac_hemi':3}
    assert outcomes(evaluation('GN156',data))['PM2']['status']=='NOT_EVALUABLE'


def test_abcd1_female_frequency_cannot_hide_a_male_observation():
    data=sex_packet(female_ac=1,male_ac=1)
    joint(data)['ac_hemi']=0  # Contradicts the explicit XY observation.
    assert outcomes(evaluation('GN105',data))['PM2']['status']=='NOT_MET'


def test_dicer1_global_af_requires_at_most_one_allele_in_each_population_and_coverage():
    data=packet(1,1000000,others={'eas':(1,1000000)})
    assert outcomes(evaluation('GN024',data))['PM2']['status']=='NOT_EVALUABLE'
    joint(data)['coverage']={'mean':20,'adequate':True}
    assert outcomes(evaluation('GN024',data))['PM2']['status']=='MET'
    data=packet(2,1000000)
    joint(data)['coverage']={'mean':20,'adequate':True}
    assert outcomes(evaluation('GN024',data))['PM2']['status']=='NOT_MET'


def test_gene_phenotype_review_is_shared_versioned_revocable_and_state_checked():
    profile=source('GN019');selected=context(profile)
    settings=reviews.settings(selected,profile)
    assert settings['kind']=='SOURCE_CONDITIONS'
    with pytest.raises(ValueError):
        reviews.save(selected,profile,state='NOT_FOUNDER',reference='Source',note='Checked',expected_revision=0,profile_digest=settings['profile_digest'])
    saved=reviews.save(selected,profile,state='CLEARED',reference=profile['source'],note='p.Gln368Ter excluded',expected_revision=0,profile_digest=settings['profile_digest'])
    data=packet(200,100000)
    assert outcomes(population.evaluate(selected,data,profile,founder_review=saved))['BS1']['status']=='MET'
    assert reviews.latest({**selected,'sample':'another sample'},profile)==saved
    assert reviews.latest({**selected,'position':selected['position']+1},profile) is None
    revoked=reviews.save(selected,profile,state='UNKNOWN',reference='',note='',expected_revision=1,profile_digest=settings['profile_digest'])
    assert outcomes(population.evaluate(selected,data,profile,founder_review=revoked))['BS1']['status']=='NOT_EVALUABLE'


def test_context_dependent_pm2_and_otc_bs1_are_rechecked_against_other_evidence():
    evaluated=evaluation('GN208',packet(1,1000000))
    assert evaluated['criteria'][0]['code']=='PM2'
    benign=[dict(code='BS2',strength='STRONG'),dict(code='BS3',strength='STRONG')]
    assert 'PM2' in population.context_conflicts(evaluated,evaluated['criteria']+benign)
    assert not population.context_conflicts(evaluated,evaluated['criteria'])
    otc=evaluation('GN156',packet(10000,100000,faf=.003),cleared=True)
    assert 'BS1' in population.context_conflicts(otc,otc['criteria']+[dict(code='BS2',strength='STRONG')])


def test_classification_preview_save_and_automatic_view_enforce_source_context_guard(tmp_path, monkeypatch):
    evaluated=evaluation('GN208',packet(1,1000000))
    selected=context(source('GN208'))
    benign=[dict(code='BS2',strength='STRONG'),dict(code='BS3',strength='STRONG')]
    criteria=evaluated['criteria']+benign
    monkeypatch.setattr(api,'_classification_selection',lambda payload:(tmp_path,selected,'signature',False))
    monkeypatch.setattr(acmg_evaluation,'population_evaluation',lambda identity,**kwargs:evaluated)
    preview=api.preview_classification(dict(context_id='synthetic',criteria=criteria))
    assert preview['requires_review'] and any('benigna' in warning for warning in preview['warnings'])
    with pytest.raises(HTTPException) as exc:
        api.save_classification(dict(signature='signature',criteria=criteria))
    assert exc.value.status_code==400 and 'benigna' in exc.value.detail
    reader=PopulationReader()
    monkeypatch.setattr(reader,'evaluate',lambda identity:copy.deepcopy(evaluated))
    automatic=reader.apply(dict(identity=selected,assessment=dict(criteria=benign,requires_review=False,warnings=[])))
    assert automatic['assessment']['classification']=='BENIGN'
    assert all(row['code']!='PM2' for row in automatic['assessment']['criteria'])
    assert outcomes({'results':automatic['population']['results']})['PM2']['status']=='NOT_MET'


def test_semidominant_context_is_distinct_and_published_count_rule_is_used():
    assert inheritance_modes({'assertions':[{'inheritance':'Semidominant inheritance'}]})==['SEMIDOMINANT']
    profile=source('GN086');selected=context(profile)
    assert selected['inheritance']==['SEMIDOMINANT']
    assert rules.select({**selected,'inheritance':['AUTOSOMAL_DOMINANT']})['policy_type']=='LOCAL_STANDARD'
    profile=source('GN157');selected=context(profile)
    assert not rules.threshold_settings(selected,profile)['enabled']
    assert rules.select(selected)['criteria']['PM2']['metric']=='AC'


def test_published_alternative_routes_cannot_be_replaced_by_local_thresholds():
    profile=source('GN135');selected=context(profile)
    with pytest.raises(ValueError, match='VCEP'):
        rules.save_thresholds(selected,{'BS1':.003,'PM2':4},expected_revision=0,profile_digest='')
    assert rules.select(selected)==profile
