"""Explicit local QC policy: recognized FILTER values warn without changing facts."""
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest

from helper_next.core import acmg_population as population, acmg_population_flags as flags
from helper_next.core import acmg_population_rules as rules, acmg_evidence_store as archive
from helper_next.core.acmg_population_chart import build
from helper_next.core.acmg_classification import combine
from test_acmg_population import identity, outcomes, packet, profile
from test_acmg_population_absence import isolated, cases, evaluate as evaluate_absence


FILTERS = list(flags.FILTER_DESCRIPTIONS)
SCENARIOS = [("BA1", .1, .09), ("BS1", .002, .0015), ("PM2", .000002, 0)]


def source_data(af, faf):
    data = packet(af, faf)
    joint = data["data"]["datasets"]["joint"]
    joint["coverage"] = dict(available=True, adequate=True, mean=30, over_20=.98)
    data["data"]["datasets"].update(exomes=copy.deepcopy(joint), genomes=copy.deepcopy(joint))
    return data


@pytest.mark.parametrize("filter_name", FILTERS)
@pytest.mark.parametrize("location", ["joint", "exomes", "genomes"])
@pytest.mark.parametrize("code,af,faf", SCENARIOS)
def test_filter_warns_in_all_three_criteria_chart_and_transfer_without_changing_numbers(filter_name, location, code, af, faf):
    data = source_data(af, faf)
    baseline = population.evaluate(identity(), data, profile())
    data["data"]["datasets"][location]["filters"] = [filter_name]
    original = copy.deepcopy(data)
    result = population.evaluate(identity(), data, profile())
    assert [c["code"] for c in result["criteria"]] == [code]
    for row in result["results"]:
        control = outcomes(baseline)[row["code"]]
        assert all(row.get(k) == control.get(k) for k in ("status", "value", "threshold", "metric", "population", "ac", "an", "dataset"))
        assert any(filter_name in w and location.upper() in w for w in row["warnings"])
    assert filter_name in result["criteria"][0]["note"]
    chart = {s["id"]: s for s in build(result)["datasets"]}
    assert all(q["status"] == "WARNING" and filter_name in q["reason"] for q in chart[location]["quality"].values())
    assert result["evidence"][location]["filters"] == [filter_name] and data == original
    assert not result["requires_review"]
    assert archive.expand(archive.compact({"population_evidence": result})) == {"population_evidence": result}


@pytest.mark.parametrize("filters", [["AS_VQSR", "unknown_filter"], None, "AS_VQSR", [None], {}])
def test_unknown_or_malformed_filters_still_block(filters):
    data = source_data(.000002, 0)
    data["data"]["datasets"]["joint"]["filters"] = filters
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert all(r["status"] == "NOT_EVALUABLE" for r in result["results"])


def test_ac0_warning_does_not_invent_verified_absence_or_a_denominator():
    data = source_data(0, 0)
    row = data["data"]["datasets"]["joint"]
    row["filters"] = ["AC0"]
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE"
    assert "Assenza non verificata" in outcomes(result)["PM2"]["reason"]
    assert "AC0" in outcomes(result)["PM2"]["warnings"][0]
    row.update(absence_evaluable=True, absence_source="Synthetic all-sites verification")
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["PM2"]["status"] == "MET"
    row["an"] = None
    assert outcomes(population.evaluate(identity(), data, profile()))["PM2"]["status"] == "NOT_EVALUABLE"


def test_many_filters_can_be_transferred_and_saved_without_losing_full_audit():
    data = source_data(.1, .09)
    for source in data["data"]["datasets"].values():
        source["filters"] = FILTERS
    result = population.evaluate(identity(), data, profile())
    assert len(result["criteria"][0]["note"]) <= 1000
    assert combine(result["criteria"])["classification"] == "BENIGN"
    assert all(any(name in warning for warning in result["warnings"]) for name in FILTERS)
    assert len(outcomes(result)["BA1"]["warnings"]) == 15
    assert all(source["filters"] == FILTERS for source in result["evidence"].values())


@pytest.mark.parametrize("filter_name", FILTERS)
def test_qualified_covered_absence_retains_filter_warning_without_fabricating_frequency(cases, filter_name):
    case = copy.deepcopy(cases[0])
    raw = case["packet"]["data"]
    raw["datasets"]["exomes"]["filters"] = [filter_name]
    result = evaluate_absence(case)
    row = outcomes(result)["PM2"]
    assert row["status"] == "MET" and row["route"] == "COVERED_ABSENCE"
    assert all(row[k] is None for k in ("value", "ac", "an"))
    assert any(filter_name in w for w in row["warnings"])


@pytest.mark.parametrize("width", [1100, 390])
@pytest.mark.parametrize("code,af,faf", SCENARIOS)
def test_browser_warning_symbol_tooltips_criterion_and_transfer(tmp_path, width, code, af, faf):
    if os.environ.get("HELPER_TEST_CLASSIFICATION_BROWSER") != "1":
        pytest.skip("Opt in to Chrome QC warning checks")
    chrome = shutil.which("google-chrome")
    if not chrome:
        pytest.skip("Chrome unavailable")
    data = source_data(af, faf)
    data["data"]["datasets"]["exomes"]["filters"] = FILTERS
    result = population.evaluate(identity(), data, profile())
    result["frequency_chart"] = build(result)
    static = Path(__file__).parents[1] / "helper_next/src/helper_variants/web/static"
    page = tmp_path / "warnings.html"
    page.write_text('''<!doctype html><html><meta charset="utf-8"><link rel="stylesheet" href=CSS>
      <style>body{font:13px Arial;margin:12px;--detail-secondary-size:12px;}</style><body>
      <script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const result=RESULT,code=CODE;
      const assert=(v,m)=>{if(!v)throw Error(m);};
      const until=async f=>{for(let n=0;n<200;n++){if(f())return;await new Promise(r=>setTimeout(r,10));}throw Error('Timed out');};
      try {
        let calls=0,transferred;
        const panel=document.createElement('div');document.body.append(panel);
        mountPopulationEvaluator(panel,{code,selection:{},call:async()=>{calls++;return structuredClone(result);},onApply:p=>{transferred=p;}});
        await until(()=>panel.querySelector('[data-population-warning]'));
        const badge=panel.querySelector('[data-population-warning="'+code+'"]');
        assert(badge.textContent==='⚠'&&badge.title.includes('AS_VQSR')&&badge.title.includes('InbreedingCoeff'),'Criterion has an explicit warning symbol and explanation');
        assert(badge.getAttribute('aria-label').includes('AC0'),'Criterion warning is accessible');
        const cell=panel.querySelector('[data-af-dataset="exomes"]');
        assert(cell.querySelector('[data-af-quality="WARNING"]'),'Chart uses yellow warnings');
        assert(!cell.querySelector('[data-af-quality="BLOCKED"]'),'Recognized FILTER values do not produce red crosses');
        const icon=cell.querySelector('.af-quality-icon');icon.focus();
        const tip=panel.querySelector('#'+icon.getAttribute('aria-describedby'));
        assert(getComputedStyle(tip).display==='block','Chart tooltip opens on keyboard focus');
        for(const filter of ['AS_VQSR','RF','VQSR','AC0','InbreedingCoeff'])assert(tip.textContent.includes(filter),'Tooltip names '+filter);
        assert(!panel.querySelector('.inline-error'),'Warnings are not styled as errors');
        const apply=panel.querySelector('[data-population-apply]');assert(!apply.disabled,'Warning does not disable transfer');apply.click();
        assert(transferred.criteria[0].code===code&&transferred.criteria[0].note.includes('AS_VQSR'),'Transfer retains the warning');
        assert(calls===1,'Warnings need no additional request');
        assert(document.documentElement.scrollWidth<=window.innerWidth+2,'Narrow layout has no page overflow');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
      </script></html>'''.replace('CSS',json.dumps((static/'variant-browser.css').as_uri()))
        .replace('MODULE',json.dumps((static/'acmg-population.js').as_uri()))
        .replace('RESULT',json.dumps(result)).replace('CODE',json.dumps(code)))
    completed = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu', '--disable-dev-shm-usage',
        '--allow-file-access-from-files', f'--user-data-dir={tmp_path / "chrome"}', f'--window-size={width},1000',
        '--virtual-time-budget=5000', '--dump-dom', page.as_uri()], capture_output=True, text=True, timeout=45)
    assert completed.returncode == 0, completed.stderr[-1500:]
    assert 'data-result="PASS"' in completed.stdout, completed.stdout[-5000:]
