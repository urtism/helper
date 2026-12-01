"""Report data must preserve criterion provenance, denominators and coverage."""
import csv
import gzip
import json

from helper_next.core import acmg_population_report as report, acmg_population as population, acmg_population_rules as rules
from helper_next.core.acmg_population_automatic import PopulationReader
from helper_next.core.acmg_sources import SourceManager
from test_acmg_population_absence import cases, isolated
from test_acmg_population import identity, packet
from test_pvs1_store import indexed


def bundle(case):
    selected = case["identity"]
    variant = {"id": 1, "reference_build": "hg19", "chromosome": "chr" + selected["chromosome"],
               **{key: selected[key] for key in ("position", "reference", "alternate")}, "samples": ["sample-one"],
               "annotations": [dict(id=i,gene="SDHAF2",transcript=tx,metadata={"fields":{"HGNC_ID":"26034"}})
                               for i,tx in ((1,"TX.1"),(2,"TX.2"))]}
    return dict(run="Synthetic", samples=[dict(key="sample-one",label="Sample one")], variants=[variant])


def knowledge(symbol, identifier):
    return dict(cache={"status":"ready"},gene_identifiers=["HGNC:26034"],associations=[dict(
        disease_id="MONDO:0017366",disease="Public fixture context",assertions=[dict(gene_id="HGNC:26034",inheritance="Autosomal dominant")])])


def readers(case):
    class Reader(PopulationReader):
        def _packet(self, selected):
            key = tuple(selected[key] for key in ("assembly","chromosome","position","reference","alternate"))
            if key not in self._packets:
                self._packets[key] = SourceManager().population(selected,attached=case["packet"]["data"])
            return self._packets[key]
    return Reader


def test_deduplicated_context_and_covered_absence_export(cases, tmp_path):
    rows, summary = report.audit(bundle(cases[0]),lookup_gene=knowledge,reader_factory=readers(cases[0]))
    assert summary["variants"] == 1 and summary["contexts"] == 1 and summary["rows"] == 3
    pm2 = next(r for r in rows if r["criterio"] == "PM2")
    assert pm2["esito"] == "MET" and pm2["tipo_regola"] == "Standard locale"
    assert pm2["trascritti"] == "TX.1 | TX.2" and pm2["campioni"] == "sample-one"
    assert pm2["coverage_regionale_sufficiente"] == "SI" and pm2["coverage_utilizzato"] == "genomes"
    assert pm2["coverage_exome_esito"] == "INCOMPLETE" and pm2["coverage_genome_basi"] == "52/52"
    assert pm2["normalizzazione"] == "NCBI_CONTEXTUAL_VCF" and pm2["assenza_qualificata"] == "QUALIFIED"
    assert pm2["ac"] is None and pm2["an"] is None and pm2["af_popolazione"] is None
    assert "AF operativa per PM2 = 0" in pm2["dati_confronto"]
    checks = json.loads(pm2["calcolo"])["evaluability"]
    assert checks["status"] == "EVALUABLE" and checks["datasets"]["joint"]["status"] == "BLOCKED"
    assert "Contesto disponibile" in pm2["note_contesto"]
    output = tmp_path / "report"
    report.export(rows,summary,output)
    with (output / "criteri_soddisfatti.csv").open(encoding="utf-8-sig",newline="") as stream:
        saved = list(csv.DictReader(stream,delimiter=";"))
    assert len(saved) == 1 and saved[0]["an"] == "" and saved[0]["criterio"] == "PM2"
    with gzip.open(output / "report_data.json.gz","rt") as stream:
        data = json.load(stream)
    assert data["summary"]["rows"] == 3 and data["columns"] == list(report.FIELDS)
    assert "__REPORT_PAYLOAD__" not in (output / "report.html").read_text()
    assert json.loads((output / "controlli_integrita.json").read_text())["status"] == "PASS"


def test_faf_comparison_is_not_mislabeled_as_observed_af():
    data = packet(.1,.09)
    data["data"]["release"] = "4.1.1"
    selected = identity()
    evaluated = population.evaluate(selected,data,rules.select(selected))
    variant = dict(reference_build="GRCh38",chromosome="1",position=1100,reference="C",alternate="T",samples=[])
    context = dict(gene="HGNC:1",gene_label="Synthetic",disease="MONDO:1",disease_label="Synthetic",
                   inheritance=["AUTOSOMAL_DOMINANT"],transcripts=set(),status="SCENARIO_DISPONIBILE",note="")
    ba1 = next(r for r in report.criterion_rows(variant,context,evaluated,data) if r["criterio"] == "BA1")
    assert ba1["esito"] == "MET" and ba1["tipo_regola"] == "Generale ACMG/ClinGen"
    assert ba1["valore_confrontato"] == .09 and ba1["af_popolazione"] == .1
    assert ba1["ac"] == 50000 and ba1["an"] == 500000 and ba1["popolazione"] == "nfe"
    assert ba1["origine_faf95"] == "GNOMAD"


def test_missing_context_still_reports_available_source_data_without_applying_criteria(cases):
    rows, summary = report.audit(bundle(cases[0]),lookup_gene=lambda *a:{"cache":{},"associations":[]},reader_factory=readers(cases[0]))
    assert all(row["esito"] == "NOT_EVALUABLE" for row in rows)
    assert all(row["coverage_regionale_sufficiente"] == "SI" for row in rows)
    assert all(row["assente_gnomad"] == "SI" and row["tipo_regola"] == "Non implementato per il contesto" for row in rows)
    assert summary["variants_any_met"] == 0


def test_coverage_summary_flag_cannot_hide_incomplete_base_counts():
    row = dict(status="ADEQUATE",adequate=True,positions_evaluated=51,positions_expected=52,mean_min=30,over_20_min=.9)
    assert not report._complete_coverage(row)


def test_personalized_vcep_is_not_labeled_as_the_original_vcep():
    profile = dict(policy_type="LOCAL_OVERRIDE",source="helper:gene-phenotype-thresholds",criteria={"PM2":{}},
                   parameters={"cspec_id":"GN999","local_override":{"base_source":"https://example.test/spec"}})
    label, source = report._policy(profile,"PM2")
    assert label == "Personalizzata (base VCEP)" and "https://example.test/spec" in source


def test_index_snapshot_is_read_only_and_omits_raw_clinical_metadata(indexed):
    _, filename, _ = indexed
    before = filename.read_bytes()
    snapshot = report.read_index(filename)
    assert len(snapshot["variants"]) == 1 and len(snapshot["samples"]) == 1
    assert snapshot["source_annotations"] == 1
    assert "pvs1_input" not in json.dumps(snapshot)
    assert "original_vcf" not in json.dumps(snapshot)
    assert filename.read_bytes() == before


def test_incomplete_historical_lookup_is_not_reported_as_observed_or_absent():
    source = dict(data={"cohorts": {"exomes": {"retrieval_status":"NOT_FOUND"},"genomes":{"status":"ERROR"}}})
    assert report._coverage({},source)[2] is None


def test_report_integrity_detects_a_fabricated_absence_denominator(cases):
    rows,_ = report.audit(bundle(cases[0]),lookup_gene=knowledge,reader_factory=readers(cases[0]))
    next(row for row in rows if row["criterio"] == "PM2")["an"] = 10000
    check = report.check_rows(rows)
    assert check["status"] == "REVIEW_REQUIRED" and "fabricated" in check["issues"][0]["issue"]
