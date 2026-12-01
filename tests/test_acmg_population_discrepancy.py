"""The Joint discrepancy warning permits explicit, auditable cohort selection."""
import copy
import json
from pathlib import Path

import pytest

from helper_next.core import acmg_population as population, acmg_population_rules as rules
from helper_next.core import acmg_population_report as report
from test_acmg_population import identity, outcomes, packet, profile


def discrepant(exome_af=.1, genome_af=.02, *, exome_faf=.09, genome_faf=.015):
    data = packet((exome_af + genome_af) / 2, max(exome_faf, genome_faf))
    datasets = data["data"]["datasets"]
    datasets["joint"]["filters"] = ["discrepant_frequencies"]
    for name, af, faf in (("exomes", exome_af, exome_faf), ("genomes", genome_af, genome_faf)):
        row = packet(af, faf)["data"]["datasets"]["joint"]
        # Independent cohorts contribute no more counts than the Joint table.
        row.update(ac=row["ac"] // 2, an=row["an"] // 2)
        group = row["populations"][0]
        group.update(ac=group["ac"] // 2, an=group["an"] // 2)
        datasets[name] = row
    return data


@pytest.mark.parametrize("highest", ["exomes", "genomes"])
def test_selects_highest_faf_with_its_own_population_counts_and_warning(highest):
    data = discrepant()
    if highest == "genomes":
        data["data"]["datasets"]["exomes"], data["data"]["datasets"]["genomes"] = (
            data["data"]["datasets"]["genomes"], data["data"]["datasets"]["exomes"])
    before = copy.deepcopy(data)
    result = population.evaluate(identity(), data, profile())
    ba1 = outcomes(result)["BA1"]
    assert ba1["status"] == "MET" and ba1["dataset"] == highest and ba1["value"] == .09
    assert (ba1["ac"], ba1["an"]) == (25000, 250000)
    assert result["dataset"] == highest
    assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    assert outcomes(result)["PM2"]["status"] == "NOT_MET"
    assert ba1["frequency_selection"]["selected_dataset"] == highest
    assert result["warnings"] and "discrepant_frequencies" in result["criteria"][0]["note"]
    assert all("discrepant_frequencies" in row["reason"] for row in result["results"])
    assert data == before
    assert result["evidence"]["joint"]["filters"] == ["discrepant_frequencies"]


def test_highest_af_does_not_replace_a_different_highest_faf():
    data = discrepant(.1, .2, exome_faf=.09, genome_faf=.04)
    ba1 = outcomes(population.evaluate(identity(), data, profile()))["BA1"]
    assert ba1["value"] == .09 and ba1["dataset"] == "exomes"


def test_insufficient_coverage_warns_without_excluding_a_valid_benign_frequency():
    data = discrepant()
    data["data"]["datasets"]["exomes"]["coverage"] = dict(available=True, adequate=False)
    data["data"]["datasets"]["joint"]["coverage"] = dict(available=True, adequate=False, method="ALL_COMPONENTS")
    result = population.evaluate(identity(), data, profile())
    ba1 = outcomes(result)["BA1"]
    assert ba1["status"] == "MET" and ba1["dataset"] == "exomes" and ba1["value"] == .09
    assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    assert ba1["frequency_selection"]["candidates"][0]["status"] == "MET"
    assert "COPERTURA gnomAD" in ba1["reason"]


@pytest.mark.parametrize("change", [
    {"filters": ["discrepant_frequencies", "unknown_filter"]}, {"flags": ["unknown_quality_flag"]},
    {"ac": None}, {"an": 0}, {"af": .99}, {"unreliable": True},
])
def test_other_joint_quality_or_count_problems_still_block(change):
    data = discrepant()
    data["data"]["datasets"]["joint"].update(change)
    result = population.evaluate(identity(), data, profile())
    assert not result["criteria"]
    assert all(row["status"] == "NOT_EVALUABLE" for row in result["results"])


def test_recognized_filtered_cohort_can_supply_highest_frequency_with_warning():
    data = discrepant()
    data["data"]["datasets"]["exomes"]["filters"] = ["RF"]
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["BA1"]["dataset"] == "exomes"
    assert outcomes(result)["BA1"]["value"] == .09
    assert any(row["code"] == "BA1" for row in result["criteria"])
    assert any("RF" in warning for warning in result["warnings"])


def test_missing_cohorts_and_inconsistent_counts_cannot_be_replaced_by_joint():
    data = discrepant()
    data["data"]["datasets"].pop("exomes")
    data["data"]["datasets"].pop("genomes")
    assert not population.evaluate(identity(), data, profile())["criteria"]
    data = discrepant()
    data["data"]["datasets"]["exomes"].update(ac=100000, an=1000001, af=100000/1000001)
    assert not population.evaluate(identity(), data, profile())["criteria"]


def test_pm2_uses_higher_frequency_and_needs_all_cohorts_to_confirm_rarity():
    data = discrepant(.000004, .000008, exome_faf=0, genome_faf=0)
    result = population.evaluate(identity(), data, profile())
    pm2 = outcomes(result)["PM2"]
    assert pm2["status"] == "MET" and pm2["dataset"] == "genomes" and pm2["value"] == .000008
    data["data"]["datasets"]["exomes"]["coverage"] = dict(available=True, adequate=False)
    result = population.evaluate(identity(), data, profile())
    assert outcomes(result)["PM2"]["status"] == "NOT_EVALUABLE" and not result["criteria"]
    data["data"]["datasets"].pop("exomes")
    assert outcomes(population.evaluate(identity(), data, profile()))["PM2"]["status"] == "NOT_EVALUABLE"


def test_pm2_high_frequency_prevents_activation_even_with_an_unusable_other_cohort():
    data = discrepant(.000004, .01, exome_faf=0, genome_faf=.005)
    data["data"]["datasets"]["exomes"]["coverage"] = dict(available=True, adequate=False)
    pm2 = outcomes(population.evaluate(identity(), data, profile()))["PM2"]
    assert pm2["status"] == "NOT_MET" and pm2["dataset"] == "genomes"


def test_pinned_vcep_dataset_cannot_be_replaced_by_a_higher_other_dataset():
    source = profile()
    source["criteria"]["BA1"]["dataset_by_release"] = {"synthetic": "genomes"}
    row = outcomes(population.evaluate(identity(), discrepant(), source))["BA1"]
    assert row["status"] == "NOT_MET" and row["dataset"] == "genomes" and row["value"] == .015
    assert "frequency_selection" not in row and row["warnings"]


def test_joint_count_specification_is_not_silently_reinterpreted_per_cohort():
    source = profile()
    source["criteria"]["BA1"]["minimum_joint_ac"] = 100000
    assert outcomes(population.evaluate(identity(), discrepant(), source))["BA1"]["status"] == "NOT_EVALUABLE"


def test_source_specific_raw_af_fallback_is_not_ranked_against_a_faf():
    source = profile()
    source["criteria"]["BS1"].update(missing_faf_metric="AF_POPMAX", missing_faf_populations=["nfe"])
    data = discrepant()
    data["data"]["datasets"]["exomes"]["grpmax_faf95"] = None
    row = outcomes(population.evaluate(identity(), data, source))["BS1"]
    assert row["status"] == "NOT_EVALUABLE" and "frequency_selection" not in row


def test_public_sdhb_replay_activates_ba1_and_preserves_warning_in_report():
    case = json.loads((Path(__file__).parent / "fixtures/acmg_population/sdhb_discrepant_20261123.json").read_text())
    selected = case["identity"]
    result = population.evaluate(selected, case["packet"], rules.select(selected))
    ba1 = outcomes(result)["BA1"]
    assert ba1["status"] == "MET" and ba1["dataset"] == "exomes" and ba1["population"] == "sas"
    assert ba1["value"] == pytest.approx(.98239724) and (ba1["ac"], ba1["an"]) == (82707, 83708)
    assert outcomes(result)["BS1"]["status"] == "SUPERSEDED"
    assert outcomes(result)["PM2"]["status"] == "NOT_MET"
    # HGDP/1KG subgroup tables overlap the main ancestries: retain them as
    # source evidence, without counting them twice in the frequency calculation.
    assert any(g["id"].startswith("hgdp:") for g in result["evidence"]["genomes"]["populations"])
    variant = dict(reference_build="GRCh38",chromosome="1",position=17033181,reference="C",alternate="A",samples=[])
    context = {**selected,"gene_label":"SDHB","disease_label":"Public context","transcripts":set(),
               "status":"SCENARIO_DISPONIBILE","note":""}
    rows = list(report.criterion_rows(variant,context,result,case["packet"]))
    exported = next(row for row in rows if row["criterio"] == "BA1")
    assert exported["dataset"] == "exomes" and exported["valore_confrontato"] == pytest.approx(.98239724)
    assert "discrepant_frequencies" in exported["motivo"]
    assert json.loads(exported["calcolo"])["frequency_selection"]["selected_dataset"] == "exomes"
    assert report.check_rows(rows)["status"] == "PASS"


@pytest.mark.parametrize("fixture_name,warning,expected_met", [
    ("sdhb_discrepant_20261123.json", "discrepant_frequencies", True),
    ("exo1_coverage_20261123.json", "COPERTURA gnomAD: Copertura EXOMES", True),
    ("exo1_insertion_quality_20261123.json", "66,02%", True),
    ("lof_flags_20261124.json", "ANNOTAZIONE LoF gnomAD", True),
    ("lof_flags_20261124.json", "REGIONE COMPLESSA gnomAD: lcr", True),
    ("ret_insertion_coverage_20261124.json", "78,61%", True),
    ("ret_insertion_coverage_20261124.json", "78,61%", False),
    ("dicer1_count_exclusions_20261124.json", "REGIONE COMPLESSA gnomAD: segdup", True),
])
def test_joint_warning_is_visible_and_transfers_with_ba1_in_browser(tmp_path, fixture_name, warning, expected_met):
    import os
    import shutil
    import subprocess
    if os.environ.get("HELPER_TEST_CLASSIFICATION_BROWSER") != "1":
        pytest.skip("Opt in to Chrome Joint warning check")
    chrome = shutil.which("google-chrome")
    if not chrome:
        pytest.skip("Chrome unavailable")
    case = json.loads((Path(__file__).parent / "fixtures/acmg_population" / fixture_name).read_text())
    if "cases" in case:
        case = case["cases"][0] if fixture_name.startswith("dicer1_") else next(
            c for c in case["cases"] if c["gene"] == ("PMS1" if "lcr" in warning else "ALK"))
    if fixture_name.startswith("ret_") and not expected_met:
        for name in ("exomes", "genomes"):
            source = case["packet"]["data"]["datasets"][name]
            source["filters"] = source["filters"] + ["unknown_filter"]  # Simulated unsupported FILTER.
    evaluated = population.evaluate(case["identity"],case["packet"],rules.select(case["identity"]))
    module = (Path(__file__).parents[1] / "helper_next/src/helper_variants/web/static/acmg-population.js").as_uri()
    page = tmp_path / "discrepancy.html"
    page.write_text('''<!doctype html><body><script type="module">
      import {mountPopulationEvaluator} from MODULE;
      const result=RESULT;
      const warning=WARNING;
      const expectedMet=EXPECTED_MET;
      const assert=(v,m)=>{if(!v)throw Error(m);};
      try {
        let transferred;
        mountPopulationEvaluator(document.body,{code:'BA1',selection:{},call:async()=>result,onApply:d=>{transferred=d;}});
        for(let i=0;i<200&&!document.querySelector('[data-population-criterion]');i++)await new Promise(r=>setTimeout(r,10));
        const ba1=document.querySelector('[data-population-criterion="BA1"]');
        assert(ba1.textContent.includes(warning),'Warning is visible beside the criterion');
        const apply=document.querySelector('[data-population-apply]');
        if(expectedMet){
          assert(ba1.textContent.includes('Soddisfatto'),'BA1 is evaluable');
          const selected=result.results.find(r=>r.code==='BA1').dataset;
          assert(ba1.textContent.includes(selected),'Selected cohort is shown');
          if(warning.includes('lcr')){
            const pm2=document.querySelector('[data-population-criterion="PM2"]');
            assert(pm2.textContent.includes('Non soddisfatto'),'PM2 excludes non-rarity before the regional gate');
          }
          if(result.identity.position===43595836){
            const pm2=document.querySelector('[data-population-criterion="PM2"]');
            assert(pm2.textContent.includes('Non soddisfatto')&&pm2.textContent.includes('AF totale:'),'RET retains the negative numerical result and actual total AF');
            assert(!pm2.textContent.includes('Confronto numerico PM2 prima della qualità'),'The same numerical result is not repeated');
          }
          const pm2Outcome=result.results.find(r=>r.code==='PM2');
          if(pm2Outcome.calculation?.failed_condition){
            const pm2=document.querySelector('[data-population-criterion="PM2"]');
            assert(pm2Outcome.value===null&&pm2.textContent.includes('Non soddisfatto'),'Count exclusion preserves NOT_MET without fabricating a frequency');
            assert(pm2.textContent.includes('AC massimo per popolazione')&&pm2.textContent.includes('massimo 1'),'DICER1 count limit is visible in plain language');
            assert(pm2.textContent.includes(pm2Outcome.population),'The supporting population is visible');
          }
          assert(!apply.disabled,'Warning alone does not block transfer');apply.click();
          assert(transferred.criteria[0].code==='BA1','BA1 transfers');
          assert(transferred.criteria[0].note.includes(warning),'Transferred evidence keeps the warning');
        }else{
          assert(ba1.textContent.includes('Non valutabile'),'BA1 remains non-evaluable');
          const reasons=result.identity.position===43595836 ? ['unknown_filter','InbreedingCoeff'] : result.source_summary?.variant_flags?.includes('lcr')
            ? ['lcr','ANNOTAZIONE LoF gnomAD']
            : ['EXOMES:','AS_VQSR','copertura non disponibile','GENOMES:','66,02%','almeno 80%'];
          for(const row of document.querySelectorAll('[data-population-criterion]')){
            for(const text of reasons)
              assert(row.textContent.includes(text),'Each criterion shows '+text);
          }
          assert(apply.disabled&&!transferred,'Unusable data cannot transfer a criterion');
        }
        document.body.dataset.result='PASS';
      }catch(e){document.body.dataset.result='FAIL';document.body.append(String(e.stack));}
      </script>'''.replace('MODULE',json.dumps(module)).replace('WARNING',json.dumps(warning))
                     .replace('EXPECTED_MET',json.dumps(expected_met)).replace('RESULT',json.dumps(evaluated)))
    result = subprocess.run([chrome,'--headless=new','--no-sandbox','--disable-gpu',
        '--disable-background-networking','--disable-dev-shm-usage','--no-first-run',
        '--allow-file-access-from-files','--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome"}','--virtual-time-budget=5000','--dump-dom',page.as_uri()],
        capture_output=True,text=True,timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-5000:]
