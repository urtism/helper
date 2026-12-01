"""Rebuild the population catalog from official CSpec JSON and reviewed recipes.

PYTHONPATH=helper_next/src python scripts/import_acmg_population_vcep.py \
    --summary /path/summary.json --documents /path/documents --imported-on YYYY-MM-DD

Use --download to explicitly acquire all registry documents from CSpec. Changed
population source digests require review of the corresponding recipe first.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import urllib.request

from helper_next.core import acmg_population_import as importer
from helper_next.core.acmg_population_publications import verify as verify_publication


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--documents", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--imported-on", required=True)
    parser.add_argument("--published-documents", type=Path,
                        help="Optional published GNxxx-version.html / GNxxx-versions.html proofs to recheck offline")
    resources = Path(importer.__file__).parent / "resources"
    parser.add_argument("--recipes", type=Path, default=resources / "acmg_population_vcep_recipes.json")
    parser.add_argument("--output", type=Path, default=resources)
    args = parser.parse_args()
    if args.download:
        with urllib.request.urlopen(importer.SUMMARY_URL, timeout=45) as response:
            summary = json.load(response)
        if summary.get("status", {}).get("code") != 200:
            raise ValueError("CSpec summary non disponibile")
        importer.write_json(args.summary, summary)
        documents = {row["svi"]["id"]: row["svi"]["iri"] for row in summary["data"]}
        def download(item):
            namespace, url = item
            if not url.startswith("https://cspec.genome.network/cspec/SequenceVariantInterpretation/id/"):
                raise ValueError("URL CSpec inatteso")
            with urllib.request.urlopen(url, timeout=45) as response:
                document = json.load(response)
            importer.write_json(args.documents / (namespace + ".json"), document)
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(download, documents.items()))
    summary = json.loads(args.summary.read_text())
    documents = {row["svi"]["id"]: json.loads((args.documents / (row["svi"]["id"] + ".json")).read_text())
                 for row in summary["data"]}
    snapshot = importer.catalog(summary, documents, args.imported_on)
    recipes = json.loads(args.recipes.read_text())
    if args.published_documents:
        index = {(entry['id'], entry['ruleset']):entry for entry in snapshot['entries']}
        for recipe in recipes['recipes']:
            if recipe.get('publication'):
                entry = index[recipe['document'], recipe['ruleset']]
                folder = args.published_documents
                proof = verify_publication(entry,
                    (folder / f"{entry['id']}-{entry['version']}.html").read_bytes(),
                    (folder / f"{entry['id']}-versions.html").read_bytes())
                if proof != recipe['publication']:
                    raise ValueError('Fonte pubblicata modificata: nuova revisione richiesta per ' + entry['id'])
    profiles = importer.compile_profiles(snapshot, recipes)
    importer.write_json(args.output / "acmg_population_vcep_catalog.json", snapshot)
    importer.write_json(args.output / "acmg_population_vcep_profiles.json", profiles)
    print(json.dumps(dict(rulesets=len(snapshot["entries"]), documents=len(documents),
                         active_profiles=len(profiles["profiles"]), reviewed_translations=len(profiles["translations"]))))


if __name__ == "__main__":
    main()
