"""Real shared component: source review, lower CI label and integer editor."""
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest


@pytest.mark.skipif(os.environ.get('HELPER_TEST_CLASSIFICATION_BROWSER') != '1',reason='Opt in to Chrome population completion check')
def test_source_review_published_count_rule_and_lower_ci_in_browser(tmp_path,monkeypatch):
    from helper_next.core import acmg_population as population
    from helper_next.core import acmg_population_rules as rules
    from helper_next.core import acmg_population_reviews as reviews
    from helper_next.core.acmg_sources import SourceManager
    from test_acmg_population_coverage import cached
    from test_acmg_population_completion import source,context
    from test_acmg_population_myh7 import packet
    monkeypatch.delenv('HELPER_ACMG_POPULATION_RULES',raising=False)
    monkeypatch.setenv('HELPER_ACMG_POPULATION_PREFERENCES_DB',str(tmp_path/'preferences.sqlite'))
    chrome=shutil.which('google-chrome')
    if not chrome:pytest.skip('Chrome unavailable')
    def prepared(profile,data,selected=None):
        selected=selected or context(profile)
        result=population.evaluate(selected,data,profile,founder_review=reviews.latest(selected,profile))
        result.update(founder_settings=reviews.settings(selected,profile),threshold_settings=rules.threshold_settings(selected,profile),
                      population_policy=rules.policy_summary(selected,profile))
        return result
    tp=source('GN009');data=packet(1000,100000,faf=.001)
    before=prepared(tp,data)
    settings=before['founder_settings']
    reviews.save(context(tp),tp,state='CLEARED',reference=tp['source'],note='Allele balance reviewed',expected_revision=0,profile_digest=settings['profile_digest'])
    after=prepared(tp,data)
    gfap=source('GN157');count=prepared(gfap,packet(1,1000000))
    ci=prepared(source('GN007'),packet(1000,100000,faf=0))
    depth=prepared(source('GN024'),SourceManager().population(context(source('GN024')),attached=cached()))
    depth['evidence_summary']={'joint':depth.pop('evidence')['joint']}
    fixtures=Path(__file__).parent/'fixtures/acmg_population/non_cancer'
    brca_packet=json.loads((fixtures/'brca1_observed_20261120.json').read_text())
    brca_context=context(source('GN092'))|brca_packet['data']['query_identity']
    brca=prepared(source('GN092'),brca_packet,brca_context)
    absent_packet=json.loads((fixtures/'brca1_not_observed_20261120.json').read_text())
    absent_context=context(source('GN092'))|absent_packet['data']['query_identity']
    settings=reviews.settings(absent_context,source('GN092'))
    reviews.save(absent_context,source('GN092'),state='CLEARED',reference=source('GN092')['source'],note='Synthetic test of coverage review',expected_revision=0,profile_digest=settings['profile_digest'])
    absent=prepared(source('GN092'),absent_packet,absent_context)
    missing_fixture=json.loads((Path(__file__).parent/'fixtures/acmg_population/rad50_not_observed_20261123.json').read_text())
    missing=population.evaluate(missing_fixture['identity'],missing_fixture['packet'],rules.select(missing_fixture['identity']))
    from helper_variants import liftover
    covered_case=json.loads((Path(__file__).parent/'fixtures/acmg_population/covered_absence_20261123.json').read_text())['cases'][0]
    monkeypatch.setattr(liftover,'_cached',lambda database,key:covered_case['projection'] if key=='GRCh37|11|61205856|A|AC' else None)
    covered_context=covered_case['identity']
    covered=prepared(rules.select(covered_context),SourceManager().population(covered_context,attached=covered_case['packet']['data']),covered_context)
    module=(Path(__file__).parents[1]/'helper_next/src/helper_variants/web/static/acmg-population.js').as_uri()
    page=tmp_path/'completion.html'
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const [before,after,count,ci,depth,brca,absent,missing,covered]=DATA;
      const assert=(ok,message)=>{if(!ok)throw Error(message);};
      const until=async f=>{for(let i=0;i<200;i++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      try {
        const reviewPanel=document.createElement('div'),countPanel=document.createElement('div'),ciPanel=document.createElement('div'),depthPanel=document.createElement('div');
        document.body.append(reviewPanel,countPanel,ciPanel,depthPanel);
        const brcaPanel=document.createElement('div'),absentPanel=document.createElement('div');document.body.append(brcaPanel,absentPanel);
        const missingPanel=document.createElement('div');document.body.append(missingPanel);
        const coveredPanel=document.createElement('div');document.body.append(coveredPanel);
        let reviewed=false,applied;
        mountPopulationEvaluator(reviewPanel,{code:'BA1',selection:{run_id:'synthetic'},call:async(path,body)=>{
          if(path==='population/founder/save'){
            assert(body.state==='CLEARED'&&body.review_reference&&body.review_note,'Explicit generic review and source required');reviewed=true;
          }else assert(path==='population/evaluate'&&!body.fetch_population,'No extra source acquisition');
          return reviewed?after:before;
        },onApply:value=>{applied=value;}});
        mountPopulationEvaluator(countPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async(path,body)=>{
          assert(path==='population/evaluate','Published count rule uses the evaluation endpoint');
          return count;
        },onApply:()=>{}});
        mountPopulationEvaluator(ciPanel,{code:'BA1',selection:{run_id:'synthetic'},call:async()=>ci,onApply:()=>{}});
        mountPopulationEvaluator(depthPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async()=>depth,onApply:()=>{}});
        mountPopulationEvaluator(brcaPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async()=>brca,onApply:()=>{}});
        mountPopulationEvaluator(absentPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async()=>absent,onApply:()=>{}});
        mountPopulationEvaluator(missingPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async()=>missing,onApply:()=>{}});
        mountPopulationEvaluator(coveredPanel,{code:'PM2',selection:{run_id:'synthetic'},call:async()=>covered,onApply:value=>{applied=value;}});
        await until(()=>reviewPanel.querySelector('[data-population-founder-save]')&&countPanel.querySelector('[data-population-apply="PM2"]')&&ciPanel.textContent.includes('99,99%'));
        assert(reviewPanel.textContent.includes('condizioni della specifica VCEP')&&!reviewPanel.textContent.includes('InSiGHT'),'Generic source review has correct title');
        const state=reviewPanel.querySelector('[data-population-founder-state]');
        assert([...state.options].map(o=>o.value).join(',')==='UNKNOWN,CLEARED,EXCEPTION','Review states are source-specific');
        assert(reviewPanel.querySelector('[data-population-apply]').disabled,'Unreviewed benign code blocked');
        state.value='CLEARED';state.dispatchEvent(new Event('input',{bubbles:true}));
        for(const field of ['reference','note']){
          const input=reviewPanel.querySelector('[data-population-founder-'+field+']');input.value='Verified source';input.dispatchEvent(new Event('input',{bubbles:true}));
        }
        reviewPanel.querySelector('[data-population-founder-save]').click();
        await until(()=>!reviewPanel.querySelector('[data-population-apply]').disabled);
        reviewPanel.querySelector('[data-population-apply]').click();assert(applied.criteria[0].code==='BA1','Reviewed code transfers');
        assert(!countPanel.querySelector('[data-population-threshold="PM2"]'),'Published count rule cannot be edited');
        assert(countPanel.querySelector('[data-population-apply="PM2"]').disabled,'Observed allele does not satisfy the verified absence requirement');
        assert(ciPanel.textContent.includes('Limite inferiore binomiale esatto'),'Lower CI is never labelled as MYH7 upper CI');
        await until(()=>depthPanel.textContent.includes('Copertura del sito'));
        assert(depthPanel.textContent.includes('Exome: 40× (copertura v4.0)')&&depthPanel.textContent.includes('Genome: 32× (copertura v3.0.1)'),'Separate depth and coverage versions remain visible');
        assert(!depthPanel.querySelector('[data-population-apply="PM2"]').disabled,'Trusted cached site coverage enables PM2');
        await until(()=>brcaPanel.textContent.includes('236530')&&absentPanel.textContent.includes('Copertura regionale'));
        assert(brcaPanel.textContent.includes('Exome v2.1.1 non-cancer')&&brcaPanel.textContent.includes('Genome v3.1.2 non-cancer')&&brcaPanel.textContent.includes('147914'),'Both historical versions and denominators are visible');
        assert(brcaPanel.querySelector('[data-population-apply="PM2"]').disabled,'Observed historical allele cannot activate PM2');
        assert(absentPanel.textContent.includes('cohort totale')&&!absentPanel.querySelector('[data-population-apply="PM2"]').disabled,'Parent coverage qualifier and reviewed paired absence remain visible');
        assert(!absentPanel.querySelector('[data-population-threshold="PM2"]'),'Published historical absence rule cannot be edited');
        await until(()=>missingPanel.textContent.includes('132608719'));
        assert(missingPanel.textContent.includes('GRCh38')&&missingPanel.textContent.includes('Variante non osservata')&&missingPanel.querySelector('[data-population-criterion="PM2"]').textContent.includes('AN'),'Lookup allele, absence and AN limitation are available');
        assert(missingPanel.textContent.includes('29.5545')&&missingPanel.textContent.includes('31.1246'),'Real regional coverage reaches the sheet');
        assert(missingPanel.querySelector('[data-population-apply="PM2"]').disabled,'Missing AN cannot become PM2 by rendering the panel');
        await until(()=>coveredPanel.textContent.includes('Assenza verificata'));
        const coveredCriterion=coveredPanel.querySelector('[data-population-criterion="PM2"]');
        assert(coveredCriterion.textContent.includes('Soddisfatto')&&coveredCriterion.textContent.includes('AF/AN non disponibili'),'Qualified absence is positive without invented frequency');
        assert(coveredCriterion.textContent.includes('Genome')&&coveredCriterion.textContent.includes('52 basi')&&coveredCriterion.textContent.includes('indel normalizzata da NCBI'),'Supporting cohort, whole-region coverage and normalization are visible');
        assert(!coveredCriterion.textContent.includes('Limite superiore binomiale')&&!coveredCriterion.textContent.includes('soglia <'),'Qualitative absence is not presented as a numerical bound');
        coveredPanel.querySelector('[data-population-apply="PM2"]').click();
        assert(applied.criteria.length===1&&applied.criteria[0].code==='PM2','Covered absence transfers only PM2');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
      </script>'''.replace('MODULE',json.dumps(module)).replace('DATA',json.dumps([before,after,count,ci,depth,brca,absent,missing,covered])))
    result=subprocess.run([chrome,'--headless=new','--no-sandbox','--disable-gpu','--disable-background-networking',
        '--disable-dev-shm-usage','--no-first-run','--allow-file-access-from-files','--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path/"chrome"}','--virtual-time-budget=5000','--dump-dom',page.as_uri()],capture_output=True,text=True,timeout=45)
    assert result.returncode==0,result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout,result.stdout[-5000:]
