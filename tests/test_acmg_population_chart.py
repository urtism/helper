"""AF plots retain source facts, metric-specific thresholds and quality gates."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core.acmg_population_chart import build
from helper_next.api import acmg_calculator as api
from test_acmg_population import identity, packet, profile, population_api, selected, indexed
from test_acmg_population_discrepancy import discrepant
from test_acmg_population_absence import isolated, cases, evaluate as evaluate_absence
from test_acmg_population_non_cancer import offline, provider, context, evaluate as evaluate_historical
from helper_next.core.acmg_sources import SourceManager


def datasets(chart):
    return {source['id']:source for source in chart['datasets']}


def example(af=.000002):
    data = packet(af, 0)
    joint = data['data']['datasets']['joint']
    joint['coverage'] = dict(available=True, adequate=True, mean=30, over_20=.95)
    data['data']['datasets'].update(exomes=copy.deepcopy(joint), genomes=copy.deepcopy(joint))
    return data


def test_chart_keeps_all_source_counts_and_does_not_change_evidence_or_criteria():
    data = example()
    evaluated = population.evaluate(identity(), data, profile())
    original = copy.deepcopy(evaluated)
    chart = build(evaluated)
    assert evaluated == original
    assert [s['id'] for s in chart['datasets']] == ['exomes','genomes','joint']
    assert chart['populations'][0]['values'] == {name:dict(af=.000002, ac=2, an=1000000) for name in datasets(chart)}
    assert all(s['quality']['PM2']['status']=='PASS' for s in chart['datasets'])
    assert {(t['code'],t['metric'],t['value']) for t in chart['thresholds']} == {
        ('BA1','FAF95',.05),('BS1','FAF95',.001),('PM2','AF',.00001)}


@pytest.mark.parametrize('af,depth,status', [(.000002, 9.99, 'BLOCKED'), (.1, 9.99, 'WARNING'),
                                             (.000002, 10, 'WARNING'), (.000002, 19.99, 'WARNING')])
def test_low_coverage_blocks_pm2_activation_only_below_the_minimum(af,depth,status):
    data = example(af)
    data['data']['datasets']['exomes']['coverage'].update(adequate=False, mean=depth, over_20=.4)
    source = datasets(build(population.evaluate(identity(), data, profile())))['exomes']
    assert source['quality']['BA1']['status']=='WARNING'
    assert source['quality']['BS1']['status']=='WARNING'
    assert source['quality']['PM2']['status']==status
    assert 'copertura' in source['quality']['PM2']['reason'].lower()
    if depth >= 10:
        assert 'copertura non ottimale' in source['quality']['PM2']['reason'].lower()


@pytest.mark.parametrize('change,reason',[({'filters':['unknown_filter']},'unknown_filter'),
    ({'flags':['unknown_flag']},'unknown_flag'),({'an':None},'AN'),({'af':.9},'discordanti')])
def test_source_quality_failures_are_red_for_all_three_criteria(change,reason):
    data=example();data['data']['datasets']['exomes'].update(change)
    source=datasets(build(population.evaluate(identity(),data,profile())))['exomes']
    assert all(q['status']=='BLOCKED' and reason in q['reason'] for q in source['quality'].values())


@pytest.mark.parametrize('flag',['lc_lof','lof_flag','lcr','segdup'])
def test_annotation_warnings_remain_yellow_for_benign_criteria(flag):
    data=example(.1);data['data']['datasets']['exomes']['flags']=[flag]
    source=datasets(build(population.evaluate(identity(),data,profile())))['exomes']
    assert all(q['status']=='WARNING' for q in source['quality'].values())
    assert all(flag in q['reason'] for q in source['quality'].values())


def test_discrepant_joint_is_red_while_usable_independent_cohorts_are_retained():
    data=discrepant()
    evaluated=population.evaluate(identity(),data,profile())
    chart=datasets(build(evaluated))
    assert evaluated['results'][0]['status']=='MET'
    assert chart['joint']['quality']['BA1']['status']=='BLOCKED'
    assert 'discrepant_frequencies' in chart['joint']['quality']['BA1']['reason']
    assert chart['exomes']['quality']['BA1']['status']=='PASS'
    assert chart['genomes']['quality']['BA1']['status']=='PASS'


def test_ancestries_do_not_pool_counts_or_include_overlapping_hgdp_and_sex_groups():
    data=example(0)
    data['data']['datasets']['genomes']['populations']=[]
    data['data']['datasets']['exomes']['populations'] += [dict(id='hgdp:nfe',af=.1,ac=1,an=10),dict(id='XX',af=.1,ac=1,an=10)]
    chart=build(population.evaluate(identity(),data,profile()))
    assert [p['id'] for p in chart['populations']]==['total','afr','amr','eas','mid','nfe','sas','asj','fin','ami','remaining','oth']
    assert chart['populations'][0]['label']=='TOT'
    nfe=next(p for p in chart['populations'] if p['id']=='nfe')
    assert nfe['label']=='NFE' and nfe['full_label']=='Non-Finnish European'
    assert chart['populations'][0]['values']['joint']==dict(af=0,ac=0,an=1000000)
    ancestry=nfe['values']
    assert ancestry['joint']==dict(af=0,ac=0,an=500000)
    assert ancestry['genomes']['af'] is None and ancestry['genomes']['quality']['PM2']['status']=='BLOCKED'


def test_absence_keeps_the_same_population_slots_without_inventing_source_counts():
    data=example()
    observed=build(population.evaluate(identity(),data,profile()))
    for source in data['data']['datasets'].values():
        source.update(presence='NOT_OBSERVED',ac=None,an=None,af=None,populations=None,filters=None)
    data['data']['retrieval_status']='NOT_FOUND'
    evaluated=population.evaluate(identity(),data,profile())
    before=copy.deepcopy(evaluated)
    absent=build(evaluated)
    assert [p['id'] for p in absent['populations']]==[p['id'] for p in observed['populations']]
    assert all(source['presence']=='NOT_OBSERVED' for source in absent['datasets'])
    assert all(value==dict(af=None,ac=None,an=None) for group in absent['populations'] for value in group['values'].values())
    assert evaluated==before


def test_qualified_absence_does_not_draw_a_zero_or_a_denominator(cases):
    evaluated=evaluate_absence(cases[0]);chart=build(evaluated)
    assert evaluated['results'][-1]['status']=='MET'
    assert all(value==dict(af=None,ac=None,an=None) for value in chart['populations'][0]['values'].values())
    source=datasets(chart)
    assert all(q['status']=='PASS' for q in source['genomes']['quality'].values())
    assert source['exomes']['quality']['PM2']['status']=='BLOCKED'
    assert source['joint']['quality']['PM2']['status']=='BLOCKED'
    assert 'Esomi' in source['joint']['quality']['PM2']['reason']
    threshold=next(t for t in chart['thresholds'] if t['code']=='PM2')
    assert threshold['value']==evaluated['profile']['criteria']['PM2']['threshold']
    assert threshold['plottable'] and threshold['metric']=='AF_GLOBAL'


@pytest.mark.parametrize('filters,status',[([], 'PASS'),(['AS_VQSR'],'WARNING'),(['unknown_filter'],'BLOCKED')])
def test_absence_quality_reports_real_problems_without_changing_clinical_results(cases,filters,status):
    cases[1]['packet']['data']['datasets']['genomes']['filters']=filters
    evaluated=evaluate_absence(cases[1])
    before=copy.deepcopy(evaluated)
    chart=build(evaluated)
    sources=datasets(chart)
    assert all(q['status']==status for q in sources['genomes']['quality'].values())
    if not filters:
        assert all(q['status']=='PASS' for source in chart['datasets'] for q in source['quality'].values())
        assert all(row['status']=='NOT_EVALUABLE' for row in evaluated['results'] if row['code'] in {'BA1','BS1'})
        assert not evaluated['warnings']
    else:
        assert all(filters[0] in q['reason'] for q in sources['genomes']['quality'].values())
    assert evaluated==before
    assert all(value['af'] is None for group in chart['populations'] for value in group['values'].values())


def test_pinned_source_cannot_be_replaced_by_other_cohorts():
    data=example();source=profile()
    source['criteria']['PM2']['dataset_by_release']={'synthetic':'exomes'}
    chart=datasets(build(population.evaluate(identity(),data,source)))
    assert chart['exomes']['quality']['PM2']['status']=='PASS'
    assert chart['genomes']['quality']['PM2']['status']=='BLOCKED'
    assert chart['joint']['quality']['PM2']['status']=='BLOCKED'


def test_compact_api_supplies_all_chart_cohorts_without_fetching_or_changing_evidence(population_api):
    payload,source,data,calls=population_api
    data.update(example())
    full=api.evaluate_population(payload)
    compact=api.evaluate_population({**payload,'include_evidence':False})
    assert compact['frequency_chart']==full['frequency_chart']
    assert len(compact['frequency_chart']['datasets'])==3
    assert compact['criteria']==full['criteria'] and compact['evidence_id']==full['evidence_id']
    assert calls==[False,False]
    source['criteria']['PM2']['threshold']=.00002
    changed=api.evaluate_population({**payload,'include_evidence':False})
    assert next(t for t in changed['frequency_chart']['thresholds'] if t['code']=='PM2')['value']==.00002


def test_historical_cohorts_keep_their_own_releases_without_a_fabricated_joint(monkeypatch,offline):
    provider(monkeypatch,counts=(10,5),fafs=(.0002,.00005))
    selected=context()
    packet=SourceManager().population(selected,fetch=True)
    evaluated=evaluate_historical(selected,packet,True)
    chart=build(evaluated)
    assert {s['id'] for s in chart['datasets']}=={'v2_1_1_exomes','v3_1_2_genomes'}
    assert {s['release'] for s in chart['datasets']}=={'2.1.1','3.1.2'}
    values=chart['populations'][0]['values']
    assert values['v2_1_1_exomes']['ac']==10 and values['v3_1_2_genomes']['ac']==5
    assert any(t['code']=='PM2' and t['metric']=='AC' and not t['plottable'] for t in chart['thresholds'])


@pytest.mark.parametrize('ac,threshold',[(1,.00001),(2,.000003)])
def test_chart_matches_the_actual_apc_conditional_pm2_branch(monkeypatch,offline,ac,threshold):
    provider(monkeypatch,counts=(ac,ac))
    selected=context('APC')
    evaluated=evaluate_historical(selected,SourceManager().population(selected,fetch=True),True)
    outcome=next(row for row in evaluated['results'] if row['code']=='PM2')
    drawn=[t for t in build(evaluated)['thresholds'] if t['code']=='PM2']
    assert len(drawn)==1 and outcome['threshold']==drawn[0]['value']==threshold
    assert (drawn[0]['operator'],drawn[0]['metric'])==(outcome['operator'],outcome['metric'])


def test_myh7_chart_uses_its_vcep_threshold_not_the_local_standard():
    from test_acmg_population_myh7 import identity as myh7_identity, packet as myh7_packet
    selected=myh7_identity();evaluated=population.evaluate(selected,myh7_packet(),rules.select(selected))
    outcome=next(row for row in evaluated['results'] if row['code']=='PM2')
    threshold=next(t for t in build(evaluated)['thresholds'] if t['code']=='PM2')
    assert threshold['value']==outcome['threshold']==.00004
    assert threshold['metric']==outcome['metric']=='AF_UPPER95'


@pytest.mark.parametrize('kind',['observed','zero','absent','covered','covered_warning','no_af','error','populations','totals'])
@pytest.mark.parametrize('width',[1100,390])
def test_browser_chart_threshold_colors_quality_tooltips_populations_and_missing_af(tmp_path,kind,width,request):
    import os
    import shutil
    import subprocess
    if os.environ.get('HELPER_TEST_CLASSIFICATION_BROWSER')!='1':
        pytest.skip('Opt in to Chrome AF chart checks')
    chrome=shutil.which('google-chrome')
    if not chrome:
        pytest.skip('Chrome unavailable')
    data=example(0 if kind=='zero' else .000002)
    data['data']['datasets']['exomes']['coverage'].update(adequate=False,mean=15,over_20=.4)
    if kind in {'absent','no_af','error'}:
        if kind=='absent':data['data']['retrieval_status']='NOT_FOUND'
        if kind=='error':data['status']='ERROR'
        for row in data['data']['datasets'].values():
            row.update(presence='NOT_OBSERVED' if kind=='absent' else 'PRESENT',ac=None,an=None,af=None,populations=None,filters=None)
    if kind in {'covered','covered_warning'}:
        case=request.getfixturevalue('cases')[1]
        if kind=='covered_warning':case['packet']['data']['datasets']['genomes']['filters']=['AS_VQSR']
        result=evaluate_absence(case)
    elif kind in {'populations','totals'}:
        fixture='msh6_total_af_20261125.json' if kind=='totals' else 'sdhb_discrepant_20261123.json'
        case=json.loads((Path(__file__).parent/'fixtures/acmg_population'/fixture).read_text())
        result=population.evaluate(case['identity'],case['packet'],rules.select(case['identity']))
    else:
        result=population.evaluate(identity(),data,profile())
    from helper_next.core.acmg_population_evaluability import build as checks
    result['evaluability']=checks(result)
    result['frequency_chart']=build(result)
    result['evidence_summary']={'joint':result.pop('evidence')['joint']}
    static=Path(__file__).parents[1]/'helper_next/src/helper_variants/web/static'
    page=tmp_path/'chart.html'
    page.write_text('''<!doctype html><html><meta charset="utf-8"><link rel="stylesheet" href=CSS>
      <style>body{font:13px Arial;max-width:1000px;margin:16px;--detail-secondary-size:12px;--detail-label-size:12px;--detail-value-size:13px;}section{min-width:0}</style>
      <body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      import {installVariantTooltips} from TOOLTIPS;
      const result=RESULT,kind=KIND;
      const assert=(v,m)=>{if(!v)throw Error(m);};
      const until=async f=>{for(let n=0;n<200;n++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      try {
        let calls=0,edited=false;
        const root=document.body.attachShadow({mode:'open'});
        root.append(document.querySelector('link').cloneNode(true));
        const disposeTooltips=installVariantTooltips(root);
        const panels={};
        for(const code of ['PM2','BA1','BS1']){
          const panel=document.createElement('section');root.append(panel);panels[code]=panel;
          mountPopulationEvaluator(panel,{code,selection:{},call:async()=>{
            calls++;const value=structuredClone(result);
            if(edited)value.frequency_chart.thresholds.find(t=>t.code==='PM2').value/=2;
            return value;
          },onApply:()=>{}});
        }
        await until(()=>root.querySelectorAll('[data-af-chart]').length===3);
        assert(calls===3,'Chart uses the existing evaluation request');
        for(const [code,panel] of Object.entries(panels)){
          const chart=panel.querySelector('[data-af-chart]');
          const visibleHints=()=>[...root.querySelectorAll('.af-quality-tooltip')].filter(t=>getComputedStyle(t).display!=='none');
          assert([...panel.querySelectorAll('[data-population-criterion]')].filter(s=>s.checkVisibility()).length===1,'Only the current criterion is expanded');
          assert(!panel.querySelector('[data-population-other-criteria]').open,'Other results are available on demand');
          assert(!panel.querySelector('[data-population-calculation="'+code+'"]')?.open,'Calculation details start collapsed');
          const checklist=panel.querySelector('[data-population-criterion="'+code+'"] [data-population-evaluability]');
          assert(checklist?.dataset.populationEvaluability===result.evaluability[code].status,'Checklist matches the criterion verdict');
          assert(checklist.querySelectorAll('[data-check-step]').length>=4,'All decision steps are visible');
          if(result.evaluability[code].blocked_at){
            assert(checklist.querySelector('[data-check-status="BLOCKED"]').dataset.checkStep===result.evaluability[code].blocked_at,'Checklist marks the exact stop');
            assert(checklist.querySelector('p')?.textContent,'Checklist explains the stop');
          }
          assert(!panel.textContent.includes('Ogni criterio usa')&&!panel.textContent.includes('PM2 dispone di due percorsi'),'Repeated generic explanations are removed');
          assert(!chart.querySelector('svg title')&&!chart.querySelector('[title]'),'Plot background, lines and headings have no native hover tooltip');
          chart.querySelector('svg').dispatchEvent(new PointerEvent('pointerover',{bubbles:true,composed:true}));
          await new Promise(r=>setTimeout(r,220));
          assert(root.querySelector('.variant-tooltip').hidden&&visibleHints().length===0,'Hovering the plot background opens no inherited tooltip');
          assert(chart.querySelectorAll('[role="tooltip"]').length===1,'Chart shares one tooltip for symbols, labels and dots');
          assert(chart.querySelectorAll('[data-af-dataset]').length===3,'Compact response keeps all source cohorts');
          assert(!chart.querySelector('select'),'All populations are visible together without a population selector');
          assert(!chart.querySelector('[data-af-quality="PASS"]'),'Healthy populations have no green check');
          for(const source of result.frequency_chart.datasets){
            for(const population of result.frequency_chart.populations){
              const cell=chart.querySelector('[data-af-dataset="'+source.id+'"] [data-af-population="'+population.id+'"]');
              const quality=population.values[source.id].quality?.[code]||source.quality[code];
              const icon=cell.querySelector('[data-af-quality]');
              const point=population.values[source.id];
              const placeholder=population.id!=='total'&&point.af===null&&!point.quality?.[code];
              assert(placeholder||quality.status==='PASS'?!icon:icon?.dataset.afQuality===quality.status,'Only reported, affected data receive a warning or cross');
            }
          }
          assert(chart.querySelectorAll('[data-af-population-label]').length===3*result.frequency_chart.populations.length,'Every dataset has its own population columns');
          assert(chart.querySelector('[data-af-threshold="PM2"]').getAttribute('stroke')==='#c42d39','PM2 is red');
          assert(chart.querySelector('[data-af-threshold="BA1"]').getAttribute('stroke')==='#18743c','BA1 is green');
          assert(chart.querySelector('[data-af-threshold="BS1"]').getAttribute('stroke')==='#429256','BS1 is green');
          for(const threshold of result.frequency_chart.thresholds){
            const line=chart.querySelector('[data-af-threshold="'+threshold.code+'"]');
            if(threshold.plottable){
              assert(Number(line.dataset.afThresholdValue)===threshold.value,'The drawn threshold retains the panel numeric value');
              assert(chart.querySelector('[data-af-threshold-key="'+threshold.code+'"]').textContent.includes(String(threshold.value)),'Raw threshold is visible alongside its percentage');
            }
          }
          assert(chart.textContent.includes('FAF95')&&chart.textContent.includes('metriche diverse'),'AF is distinguished from FAF95');
          const canvasBounds=chart.querySelector('.af-chart-canvas').getBoundingClientRect();
          assert(canvasBounds.width===1000&&canvasBounds.height===224,'Chart body retains fixed dimensions, including empty population slots');
          if(['absent','covered','covered_warning','no_af','error'].includes(kind)){
            assert(!chart.querySelector('[data-af-point]')&&chart.querySelectorAll('[data-af-missing]').length===3,'Missing AF is never drawn as zero');
            const message=['absent','covered','covered_warning'].includes(kind)?'Variante not found':kind==='error'?'Dati non disponibili':'AF non disponibile';
            assert([...chart.querySelectorAll('[data-af-missing]')].every(label=>label.textContent===message),'Each database distinguishes absence from missing AF or a lookup error');
            assert(chart.querySelectorAll('[data-af-population-label]').length===36,'Absent frequencies still show all population labels for every database');
            if(kind==='covered'){
              assert(!chart.querySelector('[data-af-quality]'),'Verified absence with adequate coverage and no filters has no quality warning or cross');
              assert(!panel.querySelector('[data-population-warning="'+code+'"]'),'Absence alone does not add a criterion warning');
            }else if(kind==='covered_warning'){
              assert(!chart.querySelector('[data-af-quality="BLOCKED"]'),'Known FILTER retains an advisory warning, not a false absence block');
              assert(chart.querySelectorAll('[data-af-quality="WARNING"]').length===1,'Only the affected database has a quality warning');
              const icon=chart.querySelector('[data-af-dataset="genomes"] [data-af-quality="WARNING"]');
              icon.focus();
              assert(chart.querySelector('#'+icon.getAttribute('aria-describedby')).textContent.includes('AS_VQSR'),'The real quality problem remains explained');
              icon.blur();
            }else assert(chart.querySelector('[data-af-quality="BLOCKED"]'),'Non-evaluable data has red cross');
          }else{
            const exome=chart.querySelector('[data-af-dataset="exomes"]');
            const expected=result.frequency_chart.datasets.find(s=>s.id==='exomes').quality[code].status;
            const total=exome.querySelector('[data-af-population="total"]');
            assert(expected==='PASS'?!total.querySelector('[data-af-quality]'):total.querySelector('[data-af-quality]').dataset.afQuality===expected,'Coverage quality depends on the open criterion');
            if(kind==='zero')assert(chart.querySelector('[data-af-point]').dataset.afValue==='0','Observed zero is retained');
            const hint=total.querySelector('.af-quality-icon');
            if(hint){
              hint.focus();
              const tip=chart.querySelector('#'+hint.getAttribute('aria-describedby'));
              await new Promise(r=>setTimeout(r,10));
              const expectedReason=kind==='zero'&&code!=='PM2'?'AC insufficiente':'copertura';
              assert(getComputedStyle(tip).display==='block'&&tip.textContent.toLowerCase().includes(expectedReason.toLowerCase()),'Tooltip explains the failed gate on keyboard focus');
              const other=exome.querySelector('[data-af-population-label="total"]');
              other.dispatchEvent(new Event('pointerenter'));
              assert(visibleHints().length===1&&tip.textContent.includes('AC/AN'),'Hovering another target while an icon has focus replaces the tooltip');
              hint.dispatchEvent(new Event('pointerenter'));
              hint.dispatchEvent(new KeyboardEvent('keydown',{key:'Escape',bubbles:true,composed:true}));
              assert(root.activeElement!==hint,'Escape closes the hint');
            }
            if(kind==='totals'&&code==='PM2'){
              const outcome=panel.querySelector('[data-population-criterion="PM2"]');
              assert(outcome.textContent.includes('Soddisfatto')&&outcome.textContent.includes('AF totale'),'PM2 uses total AF');
              assert(outcome.querySelector('[data-population-warning="PM2"]'),'PM2 displays the ancestry warning');
              const eas=exome.querySelector('[data-af-population="eas"]');
              assert(!eas.querySelector('[data-af-quality]'),'Ancestry above PM2 has no chart quality warning');
              for(const id of ['total','afr','nfe'])assert(!exome.querySelector('[data-af-population="'+id+'"] .af-quality-icon'),'Healthy '+id+' has no quality icon');
              assert(!panel.querySelector('[data-population-apply]').disabled,'Ancestry warning does not prevent transfer');
            }
            for(const icon of chart.querySelectorAll('.af-quality-icon')){
              icon.focus();await new Promise(r=>setTimeout(r,10));
              const hintBounds=chart.querySelector('#'+icon.getAttribute('aria-describedby')).getBoundingClientRect();
              const frame=chart.querySelector('.af-chart-scroll').getBoundingClientRect();
              assert(hintBounds.left>=frame.left&&hintBounds.right<=frame.right,'Quality tooltip stays readable inside the narrow viewport');
              icon.blur();
            }
            const point=chart.querySelector('[data-af-point="joint"][data-af-population="nfe"]');
            assert(Number(point.dataset.afValue)===result.frequency_chart.populations.find(p=>p.id==='nfe').values.joint.af,'NFE has its own point and source counts');
            const label=chart.querySelector('[data-af-dataset="joint"] [data-af-population-label="nfe"]');
            assert(label.textContent==='NFE'&&!label.hasAttribute('title')&&label.getAttribute('aria-label').includes('Non-Finnish European'),'Short names retain the full name without a duplicate native tooltip');
            label.focus();await new Promise(r=>setTimeout(r,10));
            const nameTip=chart.querySelector('#'+label.getAttribute('aria-describedby'));
            assert(getComputedStyle(nameTip).display==='block'&&nameTip.textContent.includes('Non-Finnish European')&&nameTip.textContent.includes('AC/AN'),'Population tooltip shows full name and exact source facts');
            label.dispatchEvent(new PointerEvent('pointerover',{bubbles:true,composed:true}));
            assert(root.querySelector('.variant-tooltip').hidden&&visibleHints().length===1,'The shared tooltip manager leaves chart hints alone');
            label.blur();
            assert(point.getAttribute('role')==='button'&&point.getAttribute('tabindex')==='0'&&!point.querySelector('title'),'AF dots are keyboard accessible and have no native tooltip');
            point.dispatchEvent(new MouseEvent('click',{bubbles:true}));
            const pointTip=chart.querySelector('#'+point.getAttribute('aria-describedby'));
            assert(visibleHints().length===1&&pointTip===nameTip&&pointTip.textContent.includes('Non-Finnish European')&&pointTip.textContent.includes('AC/AN'),'Clicking a dot opens the same styled tooltip with source counts');
            const frame=chart.querySelector('.af-chart-scroll').getBoundingClientRect();
            const pointBounds=pointTip.getBoundingClientRect();
            assert(pointBounds.left>=frame.left&&pointBounds.right<=frame.right&&pointBounds.top>=frame.top&&pointBounds.bottom<=frame.bottom,'Dot tooltip stays inside the visible chart');
            const dotBounds=point.getBoundingClientRect();
            assert(pointBounds.bottom<=dotBounds.top||pointBounds.top>=dotBounds.bottom,'Tooltip does not cover the clickable dot');
            point.dispatchEvent(new Event('pointerleave'));
            assert(visibleHints().length===1,'Click keeps dot details open after leaving the point');
            point.dispatchEvent(new PointerEvent('pointerdown',{bubbles:true,composed:true}));
            assert(visibleHints().length===1,'A click inside the shadow chart is not treated as an outside click');
            document.body.dispatchEvent(new Event('pointerdown',{bubbles:true}));
            assert(visibleHints().length===0,'An outside click closes the dot tooltip');
            point.focus();point.dispatchEvent(new KeyboardEvent('keydown',{key:'Enter',bubbles:true,composed:true}));
            assert(visibleHints().length===1,'Enter opens dot details');
            point.dispatchEvent(new KeyboardEvent('keydown',{key:'Escape',bubbles:true,composed:true}));
            assert(visibleHints().length===0,'Escape closes dot details');
            point.focus();point.dispatchEvent(new KeyboardEvent('keydown',{key:' ',bubbles:true,composed:true}));
            assert(visibleHints().length===1,'Space opens dot details');
            point.blur();
            const max=source=>Math.max(...[...chart.querySelectorAll('[data-af-point="'+source+'"]')].map(p=>Number(p.getAttribute('cx'))));
            const min=source=>Math.min(...[...chart.querySelectorAll('[data-af-point="'+source+'"]')].map(p=>Number(p.getAttribute('cx'))));
            assert(max('exomes')<min('genomes')&&max('genomes')<min('joint'),'Populations are grouped side by side within each source');
            for(const population of result.frequency_chart.populations){
              for(const source of result.frequency_chart.datasets){
                const dot=chart.querySelector('[data-af-point="'+source.id+'"][data-af-population="'+population.id+'"]');
                const value=population.values[source.id].af;
                if(value!==null){
                  assert(Number(dot.dataset.afValue)===value,'Each population retains its measured AF');
                  const limit=result.frequency_chart.thresholds.find(t=>t.code==='PM2'&&t.plottable);
                  if(value>limit.value)assert(Number(dot.getAttribute('cy'))<Number(chart.querySelector('[data-af-threshold="PM2"]').getAttribute('y1')),'Population AF above the numeric reference is plotted above its line');
                }
              }
            }
          }
          const bounds=chart.getBoundingClientRect();
          assert(bounds.right<=innerWidth+1,'Chart does not overflow the page on narrow screens');
          assert(bounds.height<390,'Chart stays compact without expanded help');
          assert(!chart.querySelector('[data-af-threshold="PM2"]').hasAttribute('data-status'),'Graph does not independently activate criteria');
        }
        assert(calls===3,'Displaying all populations does not issue extra requests');
        const oldY=panels.PM2.querySelector('[data-af-threshold="PM2"]').getAttribute('y1');
        edited=true;panels.PM2.querySelector('.classification-actions button').click();
        await until(()=>calls===4&&panels.PM2.querySelector('[data-af-threshold="PM2"]')?.getAttribute('y1')!==oldY);
        disposeTooltips();
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
      </script></html>'''.replace('CSS',json.dumps((static/'variant-browser.css').as_uri()))
        .replace('MODULE',json.dumps((static/'acmg-population.js').as_uri()))
        .replace('TOOLTIPS',json.dumps((static/'variant-tooltips.js').as_uri()))
        .replace('RESULT',json.dumps(result)).replace('KIND',json.dumps(kind)))
    completed=subprocess.run([chrome,'--headless=new','--no-sandbox','--disable-gpu','--allow-file-access-from-files',
        f'--user-data-dir={tmp_path / "chrome"}',f'--window-size={width},1000','--virtual-time-budget=6000','--dump-dom',page.as_uri()],
        capture_output=True,text=True,timeout=45)
    assert completed.returncode==0,completed.stderr[-1500:]
    assert 'data-result="PASS"' in completed.stdout,completed.stdout[-5000:]
