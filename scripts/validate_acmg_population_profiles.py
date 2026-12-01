"""Reproduce the public reference validation used by a population profile.

PYTHONPATH=helper_next/src python scripts/validate_acmg_population_profiles.py \
  tests/fixtures/acmg_population/myh7_reference.json --output /tmp/myh7-validation.json
"""
import argparse
import json
from pathlib import Path

from helper_next.core.acmg_population_import import write_json
from helper_next.core.acmg_population_validation import compare_references


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = compare_references(json.loads(args.fixture.read_text()))
    write_json(args.output, report)
    print(json.dumps(report["counts"], sort_keys=True))


if __name__ == "__main__":
    main()
