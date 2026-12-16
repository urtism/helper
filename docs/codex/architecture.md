# Architecture Map For Codex

Keep context small. Start from the user request, then open only the listed area.

## Active Areas

- `Helper.py`: legacy PyQt GUI entry point.
- `HelperGUI/`: active PyQt widgets and GUI pages.
- `bin/`: legacy pipeline engine, tool wrappers, and execution helpers used by the PyQt side.
- `scripts/`: standalone utility scripts for VCF, annotation, features, sample sheets, and demos.
- `configs/`: JSON/CFG tool, pipeline, panel, and experiment definitions.
- `files/` and `target/`: static panel/reference resources; inspect filenames first, not contents.
- `helper_next/`: newer local web app, API, core services, Nextflow bridge, and tests.
- `workflows/nextflow/`: Nextflow workflow and process modules.
- `docs/`: human documentation. `docs/codex/` is Codex-specific working guidance.

## Helper Next Layout

- `helper_next/src/helper_next/api/`: FastAPI app and route handlers.
- `helper_next/src/helper_next/core/`: project discovery, samplesheets, panels, annotation, tool resolution, Nextflow manifest/run config builders.
- `helper_next/src/helper_next/core/tool_wrappers/`: tool invocation model and wrapper registry.
- `helper_next/src/helper_next/web/static/`: static frontend (`app.js`, `styles.css`, `sections/`).
- `helper_next/src/helper_variants/`: local VCF indexing/query, biological sources and variant frontend.
- `pvs1/`: local PVS1 models, calculator and molecular analysis. `core/acmg_evaluation.py` coordinates ACMG evaluation for the API and run preparation. See [the ACMG structure guide](acmg.md).
- `helper_next/tests/`: focused tests for core/API behavior.
- `tests/test_pvs1_*.py`: local calculator, molecular fixtures and optional browser checks.

## Variants And Prepared Priority

1. Nextflow publishes the annotated VCF. `helper_variants/indexer.py` imports alleles, sample calls and transcript annotations into the run-local `variants.sqlite`.
2. `helper_variants/run_evidence.py` prepares evidence, ACMG results and sample tables. For a sample at the pagination threshold, `core/sample_variant_view.py` runs the existing Priority query for the complete sample and publishes a disposable, indexed SQLite view. Small samples continue to use `core/sample_table_cache.py` and local browser filtering.
3. Variants requests prepared pages through `api/variants.py`. The view applies filters and ordering across the whole sample using saved scores. The API attaches ACMG summaries to the visible rows. The detail can reuse the saved Priority result for a matching view.
4. The view tracks revisions of the index, scoring profile, reference, quality report and evidence sources. A change to these inputs can rebuild the view. Worksheet revisions are read separately from Priority. The page cursor binds the sample, filters, order and view generation.
5. `helper_variants/annotation_display.py` selects a table representative per gene using MANE Select, then canonical status, then VEP severity. The table shows one primary gene among the active panel genes, ordered by representative impact, overlap and gene name. The Variant Detail header uses that same selection when opened from the table. The gene tooltip lists overlapping and nearby annotations. The consequence tooltip shows a more severe effect on an alternative transcript of the primary gene. The presentation uses indexed annotation metadata and is independent of the Priority and ACMG calculations.

See [the shared variant catalog plan](../VARIANT_SHARED_CATALOG_PLAN.md#6-apertura-api-e-frontend) for the broader design and [prepared sample table tests](../../helper_next/tests/test_prepared_sample_tables.py) for the current behavior.

## Legacy Notes

- `legacy/root_gui/` contains old GUI copies for comparison. Do not edit unless specifically asked.
- Root-level `README.md`, `docs/STRUCTURE.md`, and `helper_next/README.md` already provide high-level project notes.
- Avoid scanning `.nextflow/`, `work/`, and logs for architecture questions.
