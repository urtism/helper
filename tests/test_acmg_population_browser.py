"""Real population component: distinguish general BA1 and imported manual rules."""
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest


@pytest.mark.skipif(os.environ.get("HELPER_TEST_CLASSIFICATION_BROWSER") != "1", reason="Opt in to Chrome Lynch founder-review check")
def test_lynch_founder_review_save_cross_tab_exclusion_revocation_and_error(tmp_path, monkeypatch):
    from helper_next.core import acmg_population as population
    from helper_next.core import acmg_population_rules as rules
    from helper_next.core import acmg_population_reviews as reviews
    from test_acmg_population_lynch import chosen, save_review
    from test_acmg_population_myh7 import packet
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "reviews.sqlite"))
    chrome = shutil.which("google-chrome")
    if not chrome:
        pytest.skip("Chrome unavailable")
    context = chosen()
    profile = rules.select(context)
    def evaluated():
        result = population.evaluate(context, packet(500, 200000, faf=.0003), profile,
            founder_review=reviews.latest(context, profile))
        result["founder_settings"] = reviews.settings(context, profile)
        return result
    states = [evaluated()]
    for state in ["NOT_FOUNDER", "FOUNDER", "UNKNOWN"]:
        save_review(context, state)
        states.append(evaluated())
    module = (Path(__file__).parents[1] / "helper_next/src/helper_variants/web/static/acmg-population.js").as_uri()
    page = tmp_path / "lynch-review.html"
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const states=STATES;
      const assert=(value,message)=>{if(!value)throw Error(message);};
      const until=async f=>{for(let n=0;n<200;n++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      try {
        let active=0,saves=0,fail=false,applied;
        const call=async(path,body)=>{
          if(path==='population/founder/save'){
            if(fail)throw Error('Synthetic save conflict');
            assert(body.expected_revision===active,'Expected review revision is sent');
            assert(body.review_reference&&body.review_note,'Source and reason are sent');
            assert(body.profile_digest,'Active policy digest is sent');
            active++;saves++;
            assert(body.state===states[active].founder_settings.state,'Review state is explicit');
          }else assert(path==='population/evaluate','No source acquisition or unrelated request');
          return states[active];
        };
        const one=document.createElement('div'),two=document.createElement('div');document.body.append(one,two);
        mountPopulationEvaluator(one,{code:'BS1',selection:{run_id:'synthetic'},call,onApply:data=>{applied=data;}});
        const other=mountPopulationEvaluator(two,{code:'BA1',selection:{run_id:'synthetic'},call,onApply:()=>{}});
        await until(()=>one.querySelector('[data-population-founder-save]')&&two.querySelector('[data-population-founder-save]'));
        assert(one.querySelector('[data-population-apply]').disabled,'Numeric BS1 alone cannot transfer');
        assert(one.textContent.includes('singolo')||one.textContent.includes('questo allele'),'Allele scope is visible');
        const edit=(state)=>{
          const form=one.querySelector('[data-population-founder-form]');
          const input=form.querySelector('[data-population-founder-state]');input.value=state;input.dispatchEvent(new Event('input',{bubbles:true}));
          for(const name of ['reference','note']){
            const text=form.querySelector('[data-population-founder-'+name+']');text.value='Synthetic review';text.dispatchEvent(new Event('input',{bubbles:true}));
          }
          return form;
        };
        edit('NOT_FOUNDER').querySelector('button[type=submit]').click();
        await until(()=>!one.querySelector('[data-population-apply]').disabled&&!two.querySelector('[data-population-apply]').disabled);
        one.querySelector('[data-population-apply]').click();
        assert(applied.criteria[0].code==='BS1','Reviewed BS1 transfers');
        assert(saves===1,'One explicit write refreshes the other panel through local reads');
        const form=edit('FOUNDER');assert(one.querySelector('[data-population-apply]').disabled,'Dirty review disables stale transfer');
        form.querySelector('button[type=submit]').click();
        await until(()=>one.textContent.includes('BA1/BS1 esclusi'));
        assert(one.querySelector('[data-population-apply]').disabled,'Founder allele cannot receive a benign frequency criterion');
        edit('UNKNOWN').querySelector('button[type=submit]').click();
        await until(()=>one.querySelector('[data-population-founder-state]').value==='UNKNOWN'&&active===3);
        assert(one.querySelector('[data-population-apply]').disabled,'Revoking the review removes transferable BS1');
        fail=true;edit('NOT_FOUNDER').querySelector('button[type=submit]').click();
        await until(()=>one.textContent.includes('Synthetic save conflict'));
        assert(one.querySelector('[data-population-apply]').disabled,'Failed save cannot reuse the old outcome');
        other.close();
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
      </script>'''.replace('MODULE', json.dumps(module)).replace('STATES', json.dumps(states)))
    result = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu',
        '--disable-background-networking', '--disable-dev-shm-usage', '--no-first-run',
        '--allow-file-access-from-files', '--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome"}', '--virtual-time-budget=5000', '--dump-dom', page.as_uri()],
        capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-5000:]


@pytest.mark.skipif(os.environ.get("HELPER_TEST_CLASSIFICATION_BROWSER") != "1", reason="Opt in to Chrome population check")
def test_population_policy_sources_and_general_fallback_in_browser(tmp_path, monkeypatch):
    from helper_next.core import acmg_population as population
    from helper_next.core import acmg_population_evaluability as evaluability
    from helper_next.core import acmg_population_rules as rules
    from test_acmg_population_completion import evaluation
    from test_acmg_population_myh7 import packet
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    chrome = shutil.which("google-chrome")
    if not chrome:
        pytest.skip("Chrome unavailable")
    module = (Path(__file__).resolve().parents[1] / "helper_next/src/helper_variants/web/static/acmg-population.js").as_uri()
    references = json.loads((Path(__file__).parent / "fixtures/acmg_population/myh7_reference.json").read_text())
    case = next(case for case in references["cases"] if case["reference"]["variation_id"] == 14087)
    myh7 = population.evaluate(case["identity"], case["packet"], rules.select(case["identity"]))
    myh7["population_policy"] = rules.policy_summary(case["identity"], myh7["profile"])
    from copy import deepcopy
    flagged = deepcopy(case)
    flagged["packet"]["data"]["variant_flags"] = ["segdup"]
    blocked = population.evaluate(flagged["identity"], flagged["packet"], rules.select(flagged["identity"]))
    blocked["evaluability"] = evaluability.build(blocked)
    combined = evaluation("GN126", packet(1, 1_000_000))
    combined["evaluability"] = evaluability.build(combined)
    benign = deepcopy(next(case for case in references["cases"] if case["reference"]["variation_id"] == 42900))
    benign["packet"]["data"]["datasets"]["joint"].update(grpmax_faf95=None, grpmax_faf95_population=None)
    reconstructed = population.evaluate(benign["identity"], benign["packet"], rules.select(benign["identity"]))
    page = tmp_path / "population.html"
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const assert=(value,message)=>{if(!value)throw Error(message);};
      const until=async f=>{for(let n=0;n<200;n++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      const result=(profile,policy_coverage,criteria=[])=>({profile,policy_coverage,criteria,release:'4.1.1',requires_review:false,
        results:['BA1','BS1','PM2'].map(code=>({code,status:code==='BA1'&&criteria.length?'MET':'NOT_EVALUABLE',
          metric:'FAF95',value:0.06,threshold:0.05,operator:'>',ac:6000,an:100000,reason:'Synthetic allele facts'}))});
      try {
        const general=document.createElement('div');document.body.append(general);
        let applied;
        mountPopulationEvaluator(general,{code:'BA1',selection:{},call:async()=>result(
          {id:'general-ba1',version:'test',policy_type:'GENERAL_ACMG'}, {status:'GENERAL_BA1'},[{code:'BA1'}]),onApply:data=>{applied=data;}});
        await until(()=>!general.querySelector('[data-population-apply]').disabled);
        assert(general.textContent.includes('Regola generale ACMG/ClinGen'),'General policy is identified');
        assert(general.textContent.includes('BS1 e PM2 richiedono soglie specifiche'),'No universal rarity threshold is implied');
        assert(!general.querySelector('[data-population-vcep]'),'General rules are not marked as a VCEP');
        assert(general.querySelectorAll('[data-population-criterion]').length===3,'All outcomes remain visible');
        general.querySelector('[data-population-apply]').click();assert(applied.criteria[0].code==='BA1','Only the evaluated code transfers');
        const imported=document.createElement('div');document.body.append(imported);
        mountPopulationEvaluator(imported,{code:'PM2',selection:{},call:async()=>result(null,
          {status:'VCEP_IMPORTED_REVIEW_REQUIRED',reason:'Specifica importata, condizioni da revisionare',sources:[
            {id:'GN024',version:'1.4',released:false,source:'https://cspec.genome.network/cspec/ui/svi/doc/GN024?version=1.4'}]}),onApply:()=>{throw Error('Unsupported policy must not transfer');}});
        await until(()=>imported.textContent.includes('Specifica importata'));
        assert(imported.querySelector('[data-population-apply]').disabled,'Imported prose cannot activate a criterion');
        assert(imported.querySelector('a').textContent.includes('versione non rilasciata'),'Source release state remains visible');
        assert(imported.querySelector('a').href.includes('GN024?version=1.4'),'Exact versioned source is accessible');
        assert(!imported.querySelector('[data-population-vcep]'),'Imported inactive source is not marked as an applied VCEP');
        const myh7=document.createElement('div');document.body.append(myh7);
        mountPopulationEvaluator(myh7,{code:'PM2',selection:{},call:async()=>(MYH7_RESULT),onApply:data=>{applied=data;}});
        await until(()=>!myh7.querySelector('[data-population-apply]').disabled);
        assert(myh7.textContent.includes('AF · limite superiore 95%'),'Upper CI has its own metric label');
        const vcep=myh7.querySelector('[data-population-vcep="GN002"]');
        assert(vcep&&vcep.querySelector('svg[aria-hidden="true"]'),'VCEP has its own expert-panel icon');
        assert(vcep.textContent.includes('Cardiomyopathy Expert Panel')&&vcep.textContent.includes('v2.0'),'Panel and exact version are visible');
        assert(vcep.textContent.includes('BA1, BS1, PM2'),'VCEP coverage is explicit');
        assert(vcep.querySelector('a').href.includes('GN002?version=2.0'),'Badge links to the applied specification');
        assert(myh7.textContent.includes('binomiale esatto unilaterale al 95%'),'Exact one-sided method is explained');
        assert(myh7.textContent.includes('≤1 alleli in ≥120000'),'Reviewed AC/AN route is visible');
        assert(myh7.textContent.includes('massima AF osservata'),'Ancestry selection is visible');
        assert(myh7.textContent.includes('prevalenza, penetranza'),'Applicability assumptions are available');
        myh7.querySelector('[data-population-apply]').click();
        assert(applied.criteria.length===1&&applied.criteria[0].code==='PM2','Actual MYH7 PM2 transfers');
        const rebuilt=document.createElement('div');document.body.append(rebuilt);
        mountPopulationEvaluator(rebuilt,{code:'BA1',selection:{},call:async()=>(RECONSTRUCTED_RESULT),onApply:data=>{applied=data;}});
        await until(()=>!rebuilt.querySelector('[data-population-apply]').disabled);
        const rebuiltBa1=rebuilt.querySelector('[data-population-criterion="BA1"]');
        assert(rebuiltBa1.textContent.includes('FAF95 ricalcolata dai conteggi AC/AN Joint'),'Calculated FAF origin is explicit');
        assert(rebuiltBa1.textContent.includes('metodo Poisson al 95%'),'FAF uses the Poisson method');
        assert(rebuiltBa1.textContent.includes('Intervallo di ricostruzione FAF95'),'Rounding uncertainty is visible');
        assert(!rebuiltBa1.textContent.includes('binomiale esatto'),'FAF reconstruction is distinct from PM2 upper CI');
        rebuilt.querySelector('[data-population-apply]').click();
        assert(applied.criteria.length===1&&applied.criteria[0].code==='BA1','Reconstructed BA1 transfers');
        const blocked=document.createElement('div');document.body.append(blocked);
        mountPopulationEvaluator(blocked,{code:'PM2',selection:{},call:async()=>(BLOCKED_RESULT)});
        await until(()=>blocked.querySelector('[data-population-blocker="PM2"]'));
        const blocker=blocked.querySelector('[data-population-blocker="PM2"]');
        assert(blocker.textContent==='⛔'&&blocker.title.includes('segdup'),'PM2 blockade shows its source reason');
        assert(blocked.querySelector('[data-population-apply]').disabled,'Blocked PM2 cannot be transferred');
        const combined=document.createElement('div');document.body.append(combined);
        mountPopulationEvaluator(combined,{code:'PM2',selection:{},call:async()=>(COMBINED_RESULT)});
        await until(()=>combined.querySelector('[data-population-warning="PM2"]'));
        assert(!combined.querySelector('[data-population-blocker="PM2"]'),'Valid substitute shows a warning');
        assert(combined.textContent.includes('Conteggi complessivi XX + XY'),'Combined counts are explicitly identified');
        document.body.dataset.result='PASS';
      } catch(error) {document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
      </script>'''.replace('MODULE', json.dumps(module)).replace('MYH7_RESULT', json.dumps(myh7))
          .replace('RECONSTRUCTED_RESULT', json.dumps(reconstructed)).replace('BLOCKED_RESULT', json.dumps(blocked))
          .replace('COMBINED_RESULT', json.dumps(combined)))
    result = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu',
        '--disable-background-networking', '--disable-dev-shm-usage', '--no-first-run',
        '--allow-file-access-from-files', '--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome"}', '--virtual-time-budget=5000', '--dump-dom', page.as_uri()],
        capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-4000:]


@pytest.mark.skipif(os.environ.get("HELPER_TEST_CLASSIFICATION_BROWSER") != "1", reason="Opt in to Chrome threshold editor check")
def test_local_threshold_editor_save_refresh_other_tab_error_reset_and_reopen(tmp_path, monkeypatch):
    from helper_next.core import acmg_population as population
    from helper_next.core import acmg_population_rules as rules
    from test_acmg_population import identity
    from test_acmg_population_myh7 import packet
    monkeypatch.delenv("HELPER_ACMG_POPULATION_RULES", raising=False)
    monkeypatch.setenv("HELPER_ACMG_POPULATION_PREFERENCES_DB", str(tmp_path / "thresholds.sqlite"))
    chrome = shutil.which("google-chrome")
    if not chrome:
        pytest.skip("Chrome unavailable")
    data = packet(500, 200000, faf=.002)
    def evaluated(chosen=None):
        chosen = chosen or identity()
        result = population.evaluate(chosen, data, rules.select(chosen))
        result["threshold_settings"] = rules.threshold_settings(chosen, result["profile"])
        return result
    baseline = evaluated()
    state = baseline["threshold_settings"]
    rules.save_thresholds(identity(), dict(BS1=.001, PM2=.0001), expected_revision=0, profile_digest=state["profile_digest"])
    saved = evaluated()
    rules.save_thresholds(identity(), None, expected_revision=1, profile_digest=saved["threshold_settings"]["profile_digest"], reset=True)
    reset = evaluated()
    guarded = evaluated({**identity(), "gene": "HGNC:4886"})
    module = (Path(__file__).resolve().parents[1] / "helper_next/src/helper_variants/web/static/acmg-population.js").as_uri()
    page = tmp_path / "thresholds.html"
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const baseline=BASELINE, saved=SAVED, reset=RESET;
      const assert=(v,m)=>{if(!v)throw Error(m);};
      const until=async f=>{for(let n=0;n<200;n++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      let active=baseline, applied;const calls=[];
      const call=async(path,data)=>{
        calls.push({path,data});assert(!data.fetch_population,'Editing thresholds never fetches external data');
        if(path==='population/thresholds/save'){
          assert(data.expected_revision===active.threshold_settings.revision,'Expected revision is posted');
          assert(data.profile_digest===active.threshold_settings.profile_digest,'Profile fingerprint is posted');
          if(data.thresholds.PM2>=data.thresholds.BS1)throw Error('PM2 deve essere minore di BS1');
          assert(data.thresholds.BS1===.001&&data.thresholds.PM2===.0001,'Threshold fractions are posted');active=saved;
        } else if(path==='population/thresholds/reset'){
          assert(data.expected_revision===1,'Reset checks the saved revision');active=reset;
        } else assert(path==='population/evaluate','Known endpoint');
        return structuredClone(active);
      };
      const input=(node,code)=>node.querySelector(`[data-population-threshold="${code}"]`);
      const apply=node=>node.querySelector('[data-population-apply]');
      try{
        const first=document.createElement('div'),second=document.createElement('div');document.body.append(first,second);
        const controller=mountPopulationEvaluator(first,{code:'BS1',selection:{},call,onApply:data=>{applied=data;}});
        mountPopulationEvaluator(second,{code:'PM2',selection:{},call,onApply:data=>{applied=data;}});
        await until(()=>input(first,'BS1')&&input(second,'PM2'));
        assert(first.textContent.includes('Standard locale modificabile'),'Local defaults are identified');
        assert(input(first,'BS1').value==='0.01'&&input(first,'PM2').value==='0.0001','Defaults are prefilled');
        input(first,'BS1').value='0.001';input(first,'BS1').dispatchEvent(new Event('input',{bubbles:true}));
        assert(apply(first).disabled,'Unsaved threshold edits cannot transfer old outcomes');
        first.querySelector('form').requestSubmit();
        await until(()=>first.textContent.includes('Soglie personalizzate gene–fenotipo')&&input(second,'BS1').value==='0.001');
        assert(!apply(first).disabled&&!apply(second).disabled,'Both criterion panels reevaluate');
        apply(first).click();assert(applied.criteria[0].code==='BS1'&&applied.profile.policy_type==='LOCAL_OVERRIDE','Saved threshold outcome transfers');
        controller.close();
        input(second,'BS1').value='0.00001';input(second,'BS1').dispatchEvent(new Event('input',{bubbles:true}));
        second.querySelector('form').requestSubmit();
        await until(()=>second.textContent.includes('PM2 deve essere minore di BS1'));
        assert(apply(second).disabled,'Rejected edits cannot activate stale evidence');
        [...second.querySelectorAll('button')].find(b=>b.textContent==='Rileggi soglie').click();
        await until(()=>input(second,'BS1').value==='0.001'&&!apply(second).disabled);
        second.querySelector('[data-population-threshold-reset]').click();
        await until(()=>input(second,'BS1').value==='0.01'&&second.querySelector('[data-population-threshold-reset]').disabled);
        assert(apply(second).disabled,'Reset removes the previous BS1 result');
        const reopened=document.createElement('div');document.body.append(reopened);
        mountPopulationEvaluator(reopened,{code:'BS1',selection:{},call,onApply:()=>{}});
        await until(()=>input(reopened,'BS1'));
        assert(input(reopened,'BS1').value==='0.01','Reopened panel reads the persisted reset');
        const guarded=document.createElement('div');document.body.append(guarded);
        mountPopulationEvaluator(guarded,{code:'BS1',selection:{},call:async()=>(GUARDED_RESULT),onApply:()=>{}});
        await until(()=>input(guarded,'BS1'));
        assert(guarded.textContent.includes('Il salvataggio abilita BS1 come regola locale'),'An initially unavailable rule is explicitly identified');
        assert(calls.filter(c=>c.path==='population/thresholds/save').length===2,'One successful edit and one rejected edit');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
    </script>'''.replace('MODULE', json.dumps(module)).replace('BASELINE', json.dumps(baseline))
        .replace('SAVED', json.dumps(saved)).replace('RESET', json.dumps(reset))
        .replace('GUARDED_RESULT', json.dumps(guarded)))
    result = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu',
        '--disable-background-networking', '--disable-dev-shm-usage', '--no-first-run',
        '--allow-file-access-from-files', '--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome-thresholds"}', '--virtual-time-budget=5000', '--dump-dom', page.as_uri()],
        capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-4000:]
