# Local BS1/PM2 defaults and saved gene–phenotype thresholds

BS1 and PM2 now have an explicit, editable **local standard** where no exact
executable VCEP profile is available. The initial operational values are:

| Criterion | Initial local threshold | Metric | Strength |
| --- | --- | --- | --- |
| BS1 | >0.01 (>1%) | Joint Grpmax FAF95, official or guarded reconstruction | Strong |
| PM2 | <=0.0001 (<=0.01%) | Highest measured total AF among evaluable exomes, genomes and Joint | Supporting |

These numeric defaults are configurable software presets, **not universal
ACMG/ClinGen disease thresholds**. Their resource explicitly records
`clinical_validation: false`; no prevalence, penetrance or allelic contribution
is inferred. The panel identifies local presets, VCEP profiles and customized
thresholds distinctly. The default resource is
`helper_next/src/helper_next/core/resources/acmg_population_local_standard.json`.

Since local standard version 1.3, PM2 uses the highest measured total AF among
evaluable exomes, genomes and Joint. AC/AN remain those of the selected source;
counts are never pooled. Ancestry frequencies failing the PM2 comparison generate
non-blocking warnings, including dataset, population, AF and AC/AN, in the
criterion and report. In the chart, threshold comparisons use dot positions and
colors; quality symbols do not indicate threshold crossings. Missing ancestry rows alone do not invalidate a
measured total. Technical/coverage gates still apply; Joint cannot mask a failed
component, and an observed high total still excludes rarity before coverage.
A positive valid AN remains mandatory, without a generic minimum of 2,000.
This is an explicit local HELPER policy, also used for ambiguous Lynch PM2 text;
VCEPs explicitly requiring ancestry maxima, FAF, confidence intervals or count
rules retain their own algorithms. Older standard/Lynch-derived saved thresholds
upgrade their PM2 method in memory while retaining thresholds and stored history.
Since local standard version 1.1, PM2 also has a separate
[covered-absence route](ACMG_POPULATION_PM2_DUAL_ROUTE.md): a complete negative
allele lookup, qualified indel normalization and complete adequate per-base
regional coverage can support PM2 without exact AN. This route retains null
AF/AN and does not calculate or compare an upper frequency bound. Editing the
numeric threshold changes the quantitative route only. VCEP numerical conditions
are not bypassed by the local covered-absence policy.

## Selection and clinical scope

The lookup order is:

1. Saved local profile for the exact gene, phenotype/disease identifier and
   inheritance mode.
2. Exact executable VCEP profile, retaining its source thresholds and algorithms.
3. Local BS1/PM2 standard. Imported but untranslated VCEP documents remain visible
   as references; the local preset is not labelled as an implementation of them.

General BA1 remains restricted to genes outside the imported VCEP coverage and
known exception genes. In known exception genes, the local standard also leaves
BS1 unavailable until an explicit local profile is saved; reviewed executable
VCEP profiles retain their own handling of exceptions.

The context key uses stable identifiers (HGNC and the selected MONDO/ORPHA/OMIM/HP
phenotype) plus a single supported inheritance mode. Labels, patient identifiers,
alleles, transcripts, assemblies and run identifiers do not enter that key.
Consequently a saved setting is reused across variants, samples and analyses in
the same installation, while another phenotype or inheritance mode stays separate.

`HELPER_ACMG_POPULATION_RULES` remains authoritative when explicitly configured.
In that mode, local editing is disabled, the UI explains why, and an empty
external registry still disables defaults and saved local overrides.

## Editing in the worksheet

The BS1 and PM2 panels contain numeric fields for both thresholds and a
**Salva soglie per gene–fenotipo** button. Values are entered as fractions;
the corresponding percentage and metric/operator are displayed. The initial
values are those of the selected VCEP or local profile.

Saving reevaluates cached population evidence, updates other open population
panels for that context, and returns the effective values. Editing without saving
disables transfer of the old outcome. Saving these shared settings does not save
the patient's classification: the normal transfer/save steps remain explicit.

**Ripristina profilo iniziale** removes the active override and restores the
current VCEP/local baseline. A reopen reads the saved setting or reset. A
concurrent edit is rejected with HTTP 409; the panel provides **Rileggi soglie**.

If a criterion was unavailable in the initial profile, the editor explicitly
states that saving will enable it as a local rule using the displayed metric.
An override keeps existing quality conditions, metrics, exclusions and AN guards.
Changing a PM2 threshold disables source AC/AN shortcuts tied to the old numeric
threshold. Upper frequency bands remain enforced. Profiles reject non-finite or
non-positive values, PM2 >= BS1 and, when BA1 exists, BS1 >= BA1.

## Persistence and audit

`acmg_population_preferences.py` stores heads and version history in
`acmg_population_thresholds.sqlite3`, beside the shared evidence database.
`HELPER_ACMG_POPULATION_PREFERENCES_DB` can configure a different path.
Back up this database along with the existing shared evidence archive and runs.

Read-only evaluation creates no directories or databases. Explicit save/reset
uses a transaction with an expected revision; concurrent writers cannot silently
replace one another. Each saved profile retains the original policy source,
version/fingerprint and modified thresholds. Reset creates a history entry.

Saved worksheets archive the exact effective profile through the existing public
evidence store. Changing the local thresholds alters the population evidence
digest and flags previous evaluated classifications for review. Run summaries
read current settings without repeating PVS1 analysis or acquiring external data.

API endpoints, under `/api/acmg-calculator/classification/`:

- `population/evaluate`: includes editor settings outside the clinical digest.
- `population/thresholds/save`: accepts BS1/PM2 fractions, expected revision and
  current profile digest; obtains the clinical context from the verified selection.
- `population/thresholds/reset`: restores the baseline with the same concurrency checks.

The client cannot select an arbitrary storage key, supply a replacement profile,
change the metric or silently bypass the server's context validation.

## Verification

`tests/test_acmg_population_preferences.py` covers defaults/VCEP precedence,
context isolation and reuse, persistence, reset/history, concurrent edits, invalid
thresholds, API selection checks, evaluated worksheet audit/staleness and automatic
view refresh. `tests/test_acmg_population_browser.py` covers prefilled values,
save, cross-panel refresh, rejected edits, reread, reset and reopening in Chrome.

These tests verify application behavior; the default numbers remain local
configuration values requiring disease-specific clinical interpretation.
