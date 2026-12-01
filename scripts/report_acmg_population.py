"""Create a local population audit from a minimal read-only run snapshot.

PYTHONPATH=helper_next/src python scripts/report_acmg_population.py \
  --input /tmp/acmg-run-report-input.json --output /tmp/helper-acmg-population-report

The snapshot contains variants, grouped transcript annotations and sample keys.
This command reads existing biological caches only; it does not fetch or save
patient classifications. All local gene/disease alternatives remain explicit.
"""
import argparse
import json
from pathlib import Path
import time
import zipfile

from helper_next.core import acmg_population_report as report
from helper_next.core import acmg_population_validation as validation
from helper_next.core.acmg_sources import SourceManager
from helper_next.core import acmg_population as population, acmg_population_rules as rules


def reference_checks(fixtures):
    public = validation.compare_references(json.loads((fixtures / "myh7_reference.json").read_text()))
    local = []
    for case in json.loads((fixtures / "covered_absence_20261123.json").read_text())["cases"]:
        selected = case["identity"]
        packet = SourceManager().population(selected, attached=case["packet"]["data"], fetch=False)
        evaluated = population.evaluate(selected, packet, rules.select(selected))
        pm2 = next(row for row in evaluated["results"] if row["code"] == "PM2")
        local.append(dict(name="chr" + selected["chromosome"] + ":" + str(selected["position"]) + " " + selected["reference"] + ">" + selected["alternate"],
            status=pm2["status"], expected_local_status="MET", comparison="CONCORDANT" if pm2["status"] == "MET" else "NOT_EVALUABLE",
            reason=pm2["reason"], outcome=pm2, evidence_id=evaluated["evidence_id"], type="LOCAL_POLICY_REPLAY"))
    return dict(public_references=public, local_policy_replays=local,
                scope="Published expert population assertions compared separately from local covered-absence policy replays; not a full clinical validation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help="Minimal existing run snapshot")
    source.add_argument("--index", type=Path, help="Run variants.sqlite; opened read-only")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = time.perf_counter()
    bundle = json.loads(args.input.read_text()) if args.input else report.read_index(args.index)
    fixtures = Path(__file__).resolve().parents[1] / "tests/fixtures/acmg_population"
    checks = reference_checks(fixtures)
    def progress(index, count, rows):
        print(f"Valutate {index}/{count} varianti · {rows} righe criterio", flush=True)
    rows, summary = report.audit(bundle, progress=progress)
    summary["elapsed_evaluation_seconds"] = round(time.perf_counter() - started, 3)
    report.export(rows, summary, args.output, validation=checks)
    with zipfile.ZipFile(args.output / "report_completo.zip", "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(args.output.iterdir()):
            if path.is_file() and path.name != "report_completo.zip":
                archive.write(path, path.name)
    print(json.dumps({key: summary[key] for key in ("run", "variants", "contexts", "rows", "variants_any_evaluable", "variants_any_met", "elapsed_evaluation_seconds")}, indent=2))


if __name__ == "__main__":
    main()
