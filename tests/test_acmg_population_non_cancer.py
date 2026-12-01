"""Historical cohort acquisition, independent counts and source-specific absence."""
import copy
import json
import socket
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import pytest

from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core import acmg_evidence_store as archive
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_sources import SourceManager
from helper_next.api import acmg_calculator as api
from helper_variants import gnomad_non_cancer as source, gnomad_frequency as g
from test_acmg_population import outcomes


PROFILES=json.loads((rules.RESOURCES/'acmg_population_vcep_profiles.json').read_text())['profiles']


def context(gene='BRCA1', build='GRCh38'):
    profile=next(p for p in PROFILES if p['label'].startswith(gene+' ·'))
    return dict(assembly=build,chromosome='5' if gene=='APC' else '17' if gene=='BRCA1' else '13',position=1100,
                reference='C',alternate='T',gene=profile['gene'],disease=profile['disease'],inheritance=[profile['inheritance']])


@pytest.fixture(autouse=True)
def offline(monkeypatch,tmp_path):
    monkeypatch.setattr(socket.socket,'connect',lambda *a:pytest.fail('Unexpected network'))
    monkeypatch.setenv('HELPER_ACMG_POPULATION_PREFERENCES_DB',str(tmp_path/'preferences.sqlite'))
    monkeypatch.setenv('HELPER_ACMG_EVIDENCE_DB',str(tmp_path/'evidence.sqlite'))
    monkeypatch.setenv('HELPER_GNOMAD_FREQUENCY_CACHE',str(tmp_path/'frequencies.sqlite'))
    monkeypatch.delenv('HELPER_ACMG_POPULATION_RULES',raising=False)
    monkeypatch.delenv('HELPER_GNOMAD_OFFLINE',raising=False)
    def projection(build,chrom,pos,ref,alt,**kwargs):
        return dict(status='mapped',validation={'status':'contextual_allele'},
            source=dict(reference_build=build,chromosome=chrom,position=pos,reference=ref,alternate=alt),
            target=dict(reference_build='GRCh37' if build=='GRCh38' else 'GRCh38',chromosome=chrom,
                        position=pos-100 if build=='GRCh38' else pos+100,reference=ref,alternate=alt))
    monkeypatch.setattr(source.liftover,'project_variant',projection)


def provider(monkeypatch, *, counts=(100,100), fafs=(.0015,.0015), depth=30, edit=None, total_an=None):
    calls=[]
    def request(query,variables,timeout):
        if "dataset: gnomad_r4)" in query:
            raise g.GnomadFrequencyError("Full cohort unavailable in this historical-only fixture")
        index=0 if 'gnomad_r2_1' in query else 1
        calls.append((query,variables))
        field='exome' if index==0 else 'genome'
        build='GRCh37' if index==0 else 'GRCh38'
        if 'HistoricalCoverage' in query:
            rows=[dict(pos=p,mean=depth,over_20=.95) for p in range(variables['start'],variables['stop']+1)]
            response={'data':{'region':dict(chrom=variables['chrom'],start=variables['start'],stop=variables['stop'],reference_genome=build,coverage={field:rows})}}
        elif counts[index] is None:
            response={'data':{'variant':None},'errors':[{'message':'Variant not found'}]}
        else:
            chrom,pos,ref,alt=variables['id'].split('-')
            groups=[dict(id=name,ac=counts[index] if name=='nfe' else 0,an=20000) for name in ('afr','amr','eas','nfe','sas','asj','fin','oth')]
            raw=dict(ac=counts[index],an=total_an or 160000,filters=[],flags=[],homozygote_count=0,hemizygote_count=0,populations=groups,
                     faf95=dict(popmax=fafs[index],popmax_population='nfe' if fafs[index] is not None else None))
            response={'data':{'variant':dict(variant_id=variables['id'],reference_genome=build,chrom=chrom,pos=int(pos),ref=ref,alt=alt,flags=[],
                coverage={field:dict(mean=depth,median=depth,over_20=.95)},**{field:raw})}}
        if edit:edit(response,index,query)
        return response
    monkeypatch.setattr(g,'_request_graphql',request)
    return calls


def evaluate(selected,packet,cleared=False):
    profile=rules.select(selected)
    review=dict(key=reviews.review_key(selected,profile),state='CLEARED',reference=profile['source'],note='Synthetic source conditions including parent-cohort coverage reviewed') if cleared else None
    return population.evaluate(selected,packet,profile,founder_review=review)


@pytest.mark.parametrize('gene', ['APC','BRCA1','BRCA2'])
def test_exact_context_fetches_only_its_required_historical_cohorts_and_reuses_cache(monkeypatch,tmp_path,gene):
    calls=provider(monkeypatch)
    selected=context(gene)
    packet=SourceManager().population(selected,fetch=True)
    assert len(calls)==(1 if gene=='APC' else 2)
    assert all('gnomad_r4' not in q and 'joint' not in q for q,v in calls)
    assert 'gnomad_r2_1_non_cancer' in calls[0][0] or 'gnomad_r2_1_non_cancer' in calls[-1][0]
    assert not evaluate(selected,packet)['criteria']
    actual=evaluate(selected,packet,True)
    assert [c['code'] for c in actual['criteria']]==['BA1']
    assert sum(row['ac'] for row in actual['evidence'].values())==(100 if gene=='APC' else 200)
    assert all(row['ac']==100 and row['an']==160000 for row in actual['evidence'].values())
    assert SourceManager().population(selected,fetch=True)==packet
    assert SourceManager().population(selected,fetch=False)==packet
    assert len(calls)==(1 if gene=='APC' else 2)


def test_historical_functional_flags_warn_and_preserve_original_cohort_evidence(monkeypatch):
    def add_flags(response,index,query):
        variant=(response.get('data') or {}).get('variant')
        if variant:
            variant['flags']=['lc_lof']
            variant['exome' if index==0 else 'genome']['flags']=['lof_flag']
    provider(monkeypatch,edit=add_flags)
    selected=context()
    packet=SourceManager().population(selected,fetch=True)
    result=evaluate(selected,packet,True)
    assert [r['code'] for r in result['criteria']]==['BA1']
    assert len(result['warnings'])==2 and all('ANNOTAZIONE LoF' in w for w in result['warnings'])
    assert all(r['flags']==['lof_flag'] for r in result['evidence'].values())
    assert all(c['variant_flags']==['lc_lof'] for c in result['historical_sources'].values())
    assert 'ANNOTAZIONE LoF' in result['criteria'][0]['note']


def test_historical_paired_absence_allows_only_functional_annotation_flags(monkeypatch):
    provider(monkeypatch,counts=(None,None))
    selected=context()
    packet=SourceManager().population(selected,fetch=True)
    for cohort in packet['data']['cohorts'].values():
        cohort['variant_flags']=['lc_lof']
    result=evaluate(selected,packet,True)
    assert outcomes(result)['PM2']['status']=='MET' and result['warnings']
    next(iter(packet['data']['cohorts'].values()))['variant_flags'].append('lcr')
    assert outcomes(evaluate(selected,packet,True))['PM2']['status']=='NOT_EVALUABLE'


@pytest.mark.parametrize('region', ['lcr', 'segdup'])
@pytest.mark.parametrize('gene', ['APC', 'BRCA1', 'BRCA2'])
def test_historical_regional_flags_keep_benign_thresholds_source_review_and_evidence(monkeypatch, region, gene):
    def add_flags(response,index,query):
        variant=(response.get('data') or {}).get('variant')
        if variant:
            variant['flags']=[region]
            variant['exome' if index==0 else 'genome']['flags']=[region]
    provider(monkeypatch,edit=add_flags)
    selected=context(gene)
    packet=SourceManager().population(selected,fetch=True)
    assert not evaluate(selected,packet)['criteria']  # VCEP source review is still mandatory.
    result=evaluate(selected,packet,True)
    assert [r['code'] for r in result['criteria']]==['BA1']
    assert outcomes(result)['PM2']['status']=='NOT_MET'
    assert all(r['flags']==[region] for r in result['evidence'].values())
    assert any('REGIONE COMPLESSA' in w for w in result['warnings'])
    assert 'REGIONE COMPLESSA' in result['criteria'][0]['note']


@pytest.mark.parametrize('location', ['variant', 'dataset'])
@pytest.mark.parametrize('region', ['lcr', 'segdup'])
def test_historical_paired_absence_keeps_regional_block_with_explicit_reason(monkeypatch, location, region):
    provider(monkeypatch,counts=(None,None))
    selected=context()
    packet=SourceManager().population(selected,fetch=True)
    cohort=next(iter(packet['data']['cohorts'].values()))
    if location=='variant':
        cohort['variant_flags']=[region]
    else:
        next(iter(cohort['datasets'].values()))['flags']=[region]
    result=evaluate(selected,packet,True)
    row=outcomes(result)['PM2']
    assert row['status']=='NOT_EVALUABLE' and region in row['reason'] and 'mappabilità' in row['reason']
    flagged=next(r for r in row['source_results'] if region in r.get('reason',''))
    assert flagged['status']=='NOT_EVALUABLE'
    assert not result['criteria'] and any('REGIONE COMPLESSA' in w for w in result['warnings'])


def test_offline_read_never_projects_fetches_or_creates_a_database(monkeypatch,tmp_path):
    monkeypatch.setattr(source.liftover,'project_variant',lambda *a,**k:pytest.fail('Unexpected projection'))
    monkeypatch.setattr(g,'_request_graphql',lambda *a,**k:pytest.fail('Unexpected acquisition'))
    database=tmp_path/'new'/'missing.sqlite'
    packet=SourceManager(population_database=database).population(context(),fetch=False)
    assert packet['status']=='NOT_QUERIED' and not database.parent.exists()
    assert not evaluate(context(),packet)['criteria']


@pytest.mark.parametrize('fafs,counts,expected', [((0,.0015),(1,100),'STAND_ALONE'),((.00005,.0002),(5,10),'STRONG'),((.00005,0),(5,1),'SUPPORTING')])
def test_brca_uses_strongest_satisfied_independent_cohort_not_the_sum(monkeypatch,fafs,counts,expected):
    provider(monkeypatch,fafs=fafs,counts=counts)
    selected=context()
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    assert len(result['criteria'])==1 and result['criteria'][0]['strength']==expected
    assert len(outcomes(result)[result['criteria'][0]['code']]['source_results'])==2


def test_missing_v2_faf_uses_verified_historical_population_policy(monkeypatch):
    provider(monkeypatch,fafs=(None,None))
    selected=context('APC')
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    row=outcomes(result)['BA1']
    assert row['status']=='MET' and row['faf_source']=='RECONSTRUCTED'
    assert {p['population'] for p in row['faf_calculation']['populations']}=={'afr','amr','eas','nfe','sas'}
    assert 'mid' in row['faf_calculation']['excluded_populations']


@pytest.mark.parametrize('count,total,expected', [(1,160000,'MET'),(2,160000,'NOT_MET'),(3,1000000,'MET'),(4,1000000,'NOT_MET')])
def test_apc_observed_rarity_and_inclusive_source_boundary(monkeypatch,count,total,expected):
    provider(monkeypatch,counts=(count,1),fafs=(0,0),total_an=total)
    selected=context('APC')
    row=outcomes(evaluate(selected,SourceManager().population(selected,fetch=True),True))['PM2']
    assert row['status']==expected
    if count>=2:assert row['operator']=='<=' and row['threshold']==.000003


@pytest.mark.parametrize('gene',['BRCA1','BRCA2'])
def test_brca_paired_absence_requires_two_complete_lookups_region_and_explicit_coverage_review(monkeypatch,gene):
    calls=provider(monkeypatch,counts=(None,None))
    selected=context(gene)
    packet=SourceManager().population(selected,fetch=True)
    assert len(calls)==4
    assert outcomes(evaluate(selected,packet))['PM2']['status']=='NOT_EVALUABLE'
    result=evaluate(selected,packet,True)
    row=outcomes(result)['PM2']
    assert row['status']=='MET' and result['criteria'][0]['code']=='PM2'
    assert row['calculation']['denominator_inferred'] is False
    assert all(r['ac'] is None and r['an'] is None and r['presence']=='NOT_OBSERVED' for r in result['evidence'].values())
    assert all(r['coverage']['subset']=='all' for r in result['evidence'].values())


@pytest.mark.parametrize('depth,counts,expected', [(25,(None,None),'MET'),(24.99,(None,None),'NOT_EVALUABLE'),(30,(1,None),'NOT_MET'),(30,(None,1),'NOT_MET')])
def test_brca_never_calls_a_singleton_absent_and_requires_25x_region(monkeypatch,depth,counts,expected):
    provider(monkeypatch,counts=counts,fafs=(0,0),depth=depth)
    selected=context()
    assert outcomes(evaluate(selected,SourceManager().population(selected,fetch=True),True))['PM2']['status']==expected


def cache_full_cohort(selected, *, depth=25, observed=False):
    allele = g._identity_allele(selected)
    variant = None
    if observed:
        counts = dict(ac=1, an=200_000, homozygote_count=0, hemizygote_count=0, filters=[])
        coverage = dict(mean=30, median=30, over_20=.95)
        variant = dict(variant_id="-".join(map(str, allele[1:])), reference_genome="GRCh38",
                       coverage={"exome": coverage, "genome": coverage}, joint=counts)
    raw = g._parse_response({"data": {"variant": variant}}, g.DATASETS["GRCh38"], allele, None)
    if not observed:
        region = g._region_coverage_context(allele)
        g._apply_region_coverage(region, {
            name: [dict(pos=pos, mean=mean, over_20=.95) for pos in range(region["start"], region["stop"] + 1)]
            for name, mean in (("exome", depth), ("genome", 20))
        })
        raw["region_coverage"] = region
    g._store(g.cache_path(), g.cache_key(*allele), raw)


@pytest.mark.parametrize("gene,missing,depth,observed,expected", [
    ("BRCA1", {0}, 25, False, "MET"),
    ("BRCA2", {0, 1}, 25, False, "MET"),
    ("BRCA1", {0}, 24.99, False, "NOT_EVALUABLE"),
    ("BRCA2", {0}, 25, True, "NOT_MET"),
])
def test_brca_uses_full_v4_when_historical_lookup_is_unavailable(monkeypatch, gene, missing, depth, observed, expected):
    from helper_next.core import acmg_population_evaluability as evaluability
    from helper_next.core import acmg_population_report as report
    from helper_next.core.acmg_population_absence import LOCAL_POLICY_SOURCE

    def edit(response, index, query):
        if index in missing and "HistoricalCoverage" not in query:
            response.update(data={}, errors=[{"message": "Subset unavailable"}])

    provider(monkeypatch, counts=(None, None), edit=edit)
    selected = context(gene)
    cache_full_cohort(selected, depth=depth, observed=observed)
    acquired = SourceManager().population(selected, fetch=True)
    assert acquired["data"]["full_cohort"]["release"] == g.FREQUENCY_RELEASE
    result = PopulationReader([selected]).evaluate(selected)
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == expected
    assert pm2["calculation"]["fallback_from"] == "non_cancer"
    assert any("coorte completa" in warning for warning in pm2["warnings"])
    assert result["evidence"]["exomes"]["release"] == g.FREQUENCY_RELEASE
    assert [row["status"] for row in result["historical_sources"].values()] == [
        "ERROR" if index in missing else "AVAILABLE" for index in (0, 1)]
    if expected == "MET":
        assert pm2["dataset"] == "exomes" and pm2["calculation"]["comparison_af"] == 0
        assert pm2["calculation"]["datasets"]["exomes"]["positions_evaluated"] == 51
        assert all(pm2[key] is None for key in ("value", "ac", "an"))
        assert [(row["code"], row["source"]) for row in result["criteria"]] == [("PM2", LOCAL_POLICY_SOURCE)]
        checks = evaluability.build(result)
        assert checks["PM2"]["datasets"]["exomes"]["status"] != "BLOCKED"
        assert checks["BA1"]["datasets"]["exomes"]["status"] == "BLOCKED"
        monkeypatch.setattr(api, "_classification_selection", lambda payload: (None, selected, None, None))
        compact = api.evaluate_population({"include_evidence": False})
        assert compact["evidence_summary"]["exomes"]["release"] == g.FREQUENCY_RELEASE
        assert compact["criteria"][0]["source"] == LOCAL_POLICY_SOURCE
        variant = {**selected, "reference_build": selected["assembly"]}
        report_context = dict(selected, gene_label=gene, disease_label="Predisposizione al cancro",
                              transcripts=[], status="SCENARIO_DISPONIBILE", note="")
        exported = list(report.criterion_rows(variant, report_context, result, acquired))
        pm2_row = next(row for row in exported if row["criterio"] == "PM2")
        assert pm2_row["release_gnomad"] == g.FREQUENCY_RELEASE and pm2_row["status_sorgente"] == "AVAILABLE"
        assert report.check_rows(exported)["status"] == "PASS"
    else:
        assert not result["criteria"]


def test_brca_observation_in_either_historical_subset_prevents_fallback(monkeypatch):
    def edit(response, index, query):
        if index == 0 and "HistoricalCoverage" not in query:
            response.update(data={}, errors=[{"message": "Subset unavailable"}])

    provider(monkeypatch, counts=(None, 1), edit=edit)
    selected = context()
    cache_full_cohort(selected)
    packet = SourceManager().population(selected, fetch=True)
    assert "full_cohort" not in packet["data"]
    assert outcomes(evaluate(selected, packet))["PM2"]["status"] == "NOT_MET"


@pytest.mark.parametrize('failure',['server','missing_alias','wrong_allele','wrong_build','incomplete_region','wrong_region','coverage_error'])
def test_source_failures_cannot_activate_brca_absence(monkeypatch,failure):
    def edit(response,index,query):
        regional='HistoricalCoverage' in query
        if failure=='server' and not regional:response['errors']=[{'message':'Internal server error'}]
        if failure=='missing_alias' and not regional:response['data']={}
        if failure=='wrong_allele' and not regional:
            response['data']['variant']={'variant_id':'wrong','reference_genome':'GRCh38'};response.pop('errors',None)
        if failure=='wrong_build' and regional:response['data']['region']['reference_genome']='wrong'
        if failure=='incomplete_region' and regional:
            for rows in response['data']['region']['coverage'].values():rows.pop()
        if failure=='wrong_region' and regional:response['data']['region']['start']+=1
        if failure=='coverage_error' and regional:response['errors']=[{'message':'Coverage unavailable'}]
    provider(monkeypatch,counts=(None,None),edit=edit)
    selected=context()
    assert outcomes(evaluate(selected,SourceManager().population(selected,fetch=True),True))['PM2']['status']=='NOT_EVALUABLE'


def test_apc_null_lookup_and_indel_brca_never_create_absence_counts(monkeypatch):
    provider(monkeypatch,counts=(None,None))
    selected=context('APC')
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    assert not result['criteria']
    selected={**context(),'alternate':'TA'}
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    assert outcomes(result)['PM2']['status']=='NOT_EVALUABLE'


def test_both_builds_and_projection_errors_are_bound_to_source_allele(monkeypatch):
    provider(monkeypatch)
    selected=context(build='GRCh37')
    packet=SourceManager().population(selected,fetch=True)
    assert evaluate(selected,packet,True)['criteria']
    changed=copy.deepcopy(packet)
    changed['data']['cohorts']['v2_1_1_exomes']['source_allele']['position']+=1
    changed['data']['cohorts']['v3_1_2_genomes']['projection']['target']['reference']='G'
    assert not evaluate(selected,changed,True)['criteria']


def test_population_reader_keeps_historical_and_v4_packets_separate(monkeypatch):
    calls=provider(monkeypatch)
    selected=context()
    SourceManager().population(selected,fetch=True)
    reader=PopulationReader()
    before=reader.view_revision(selected)
    assert outcomes(reader.evaluate(selected))['BA1']['status']=='NOT_EVALUABLE'  # review outstanding
    profile=rules.select(selected)
    settings=reviews.settings(selected,profile)
    reviews.save(selected,profile,state='CLEARED',reference=profile['source'],note='Synthetic review',expected_revision=0,profile_digest=settings['profile_digest'])
    assert reader.view_revision(selected)!=before
    assert reader.evaluate(selected)['criteria'][0]['code']=='BA1'
    assert len(calls)==2


def test_concurrent_requests_share_acquisition(monkeypatch):
    calls=provider(monkeypatch)
    with ThreadPoolExecutor(max_workers=3) as executor:
        packets=list(executor.map(lambda _:SourceManager().population(context(),fetch=True),range(3)))
    assert len(calls)==2 and packets[0]==packets[1]==packets[2]


@pytest.mark.parametrize('faf,code,strength',[(.001,'BS1','STRONG'),(.0010001,'BA1','STAND_ALONE'),
    (.0001,'BS1','SUPPORTING'),(.0001001,'BS1','STRONG'),(.00002,None,None),(.0000201,'BS1','SUPPORTING')])
def test_brca_exact_benign_boundaries(monkeypatch,faf,code,strength):
    provider(monkeypatch,fafs=(faf,faf))
    selected=context()
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    assert [(r['code'],r['strength']) for r in result['criteria']]==([(code,strength)] if code else [])


def test_compact_api_keeps_both_historical_counts_and_coverage(monkeypatch):
    provider(monkeypatch,counts=(10,5),fafs=(.0002,.00005))
    selected=context()
    SourceManager().population(selected,fetch=True)
    monkeypatch.setattr(api,'_classification_selection',lambda payload:(None,selected,None,None))
    full=api.evaluate_population({})
    compact=api.evaluate_population({'include_evidence':False})
    assert full['evidence_id']==compact['evidence_id']
    assert set(compact['evidence_summary'])=={'v2_1_1_exomes','v3_1_2_genomes'}
    assert compact['evidence_summary']['v2_1_1_exomes']['ac']==10
    assert compact['evidence_summary']['v3_1_2_genomes']['ac']==5
    assert compact['evidence_summary']['v3_1_2_genomes']['coverage']['subset']=='all'


@pytest.mark.parametrize('key',['source_allele','release','subset','source_dataset'])
def test_tampered_row_provenance_does_not_activate_absence(monkeypatch,key):
    provider(monkeypatch,counts=(None,None))
    selected=context()
    packet=SourceManager().population(selected,fetch=True)
    packet['data']['cohorts']['v2_1_1_exomes']['datasets']['exomes'][key]='wrong'
    assert not evaluate(selected,packet,True)['criteria']


def test_real_public_brca1_observations_remain_separate_and_never_meet_pm2():
    packet=json.loads((Path(__file__).parent/'fixtures/acmg_population/non_cancer/brca1_observed_20261120.json').read_text())
    selected=packet['data']['query_identity']|{k:context()[k] for k in ('gene','disease','inheritance')}
    result=evaluate(selected,packet,True)
    assert result['evidence']['v2_1_1_exomes']['ac']==2
    assert result['evidence']['v2_1_1_exomes']['an']==236530
    assert result['evidence']['v3_1_2_genomes']['ac']==1
    assert result['evidence']['v3_1_2_genomes']['an']==147914
    assert outcomes(result)['PM2']['status']=='NOT_MET'


def test_real_public_site_absence_keeps_null_an_and_requires_documented_coverage_review():
    packet=json.loads((Path(__file__).parent/'fixtures/acmg_population/non_cancer/brca1_not_observed_20261120.json').read_text())
    selected=packet['data']['query_identity']|{k:context()[k] for k in ('gene','disease','inheritance')}
    assert outcomes(evaluate(selected,packet))['PM2']['status']=='NOT_EVALUABLE'
    result=evaluate(selected,packet,True)  # Synthetic review for software verification only.
    assert outcomes(result)['PM2']['status']=='MET'
    assert all(row['an'] is None and row['ac'] is None for row in result['evidence'].values())


def test_omitted_product_is_an_error_not_an_absent_allele(monkeypatch):
    def edit(response,index,query):
        if 'HistoricalCoverage' not in query:
            response['data']['variant'].pop('exome' if index==0 else 'genome')
    provider(monkeypatch,edit=edit)
    packet=SourceManager().population(context(),fetch=True)
    assert all(c['status']=='ERROR' for c in packet['data']['cohorts'].values())
    assert not evaluate(context(),packet,True)['criteria']


def test_failed_coverage_retries_after_backoff_without_refetching_immediately(monkeypatch):
    def edit(response,index,query):
        if 'HistoricalCoverage' in query:response['errors']=[{'message':'Coverage unavailable'}]
    calls=provider(monkeypatch,counts=(None,None),edit=edit)
    first=source.lookup(context(),fetch=True)
    assert len(calls)==4
    assert source.lookup(context(),fetch=True)==first and len(calls)==4
    database=source.Path(g.cache_path())
    for name in source.SOURCES:
        key=source._key(context(),name)
        value=source._read(database,key)
        value['retrieved_at']='2000-01-01T00:00:00+00:00'
        source._store(database,key,value)
    source.lookup(context(),fetch=True)
    assert len(calls)==8


def test_previous_benign_only_review_cannot_clear_new_paired_absence_coverage(monkeypatch):
    provider(monkeypatch,counts=(None,None))
    selected=context()
    current=rules.select(selected)
    earlier=copy.deepcopy(current)
    earlier['criteria'].pop('PM2')
    settings=reviews.settings(selected,earlier)
    reviews.save(selected,earlier,state='CLEARED',reference=earlier['source'],note='Earlier benign founder review only',expected_revision=0,profile_digest=settings['profile_digest'])
    assert reviews.review_key(selected,earlier)!=reviews.review_key(selected,current)
    assert reviews.latest(selected,current) is None
    packet=SourceManager().population(selected,fetch=True)
    assert outcomes(evaluate(selected,packet))['PM2']['status']=='NOT_EVALUABLE'


def test_historical_provenance_is_shared_and_restored_with_the_full_evidence(monkeypatch):
    provider(monkeypatch)
    selected=context()
    result=evaluate(selected,SourceManager().population(selected,fetch=True),True)
    saved=archive.compact({'population_evidence':result})
    assert 'historical_sources' not in saved['population_evidence']
    assert archive.expand(saved)=={'population_evidence':result}
    another=copy.deepcopy(result)
    another['identity']['sample']='private-sample'
    other=archive.compact({'population_evidence':another})
    assert other['population_evidence']['evidence_ref']==saved['population_evidence']['evidence_ref']
