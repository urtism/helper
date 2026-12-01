# Read-only PM2 / BS1 / BA1 run audit

```bash
PYTHONPATH=helper_next/src python scripts/report_acmg_population.py \
  --index /path/to/results/VARIANT_VIEWER/variants.sqlite \
  --output /tmp/helper-acmg-population-report
```

An existing minimal JSON snapshot can instead be supplied with `--input`.
The index is opened with SQLite `mode=ro`, within one read transaction. The
snapshot contains alleles, sample membership and only the structured gene-ID
annotation fields needed for context construction. Raw VCFs, genotypes and
clinical metadata are omitted. No saved patient classification is modified.
Population evaluation and reference replays reuse existing caches without HTTP
requests. A bounded gene lookup cache and one per-variant population reader
avoid repeated acquisitions across transcripts and disease contexts.

## Artifacts

- `report.html`: standalone, compressed inline data; search and filters by
  variant/gene/phenotype, sample, criterion, outcome and policy. Pagination
  bounds DOM size. All values are inserted as text, not untrusted HTML.
- `criteri_completi.csv`: all three criterion outcomes, including blocked and
  unavailable contexts; UTF-8 BOM, semicolon separator for spreadsheet import.
- `criteri_soddisfatti.csv`: only `MET` criterion rows.
- `report_data.json.gz`: complete rows, summary and reference results.
- `riepilogo.json`: counts, blockers, source snapshot date and evaluator version.
- `validazione_riferimenti.json`: published expert criterion comparison and
  separately labeled local covered-absence policy replays.
- `controlli_integrita.json`: independent arithmetic and export consistency checks.
- `report_completo.zip`: portable bundle including the artifacts above.

The report is local. It contains sample identifiers needed for filtering and
should be kept with the user's analysis exports, outside repository source
files. Generated clinical reports are not committed to the repository.

## Meaning of a row

Each row is a criterion for one allele, gene, disease and inheritance scenario.
Transcripts sharing that context are deduplicated and listed together. All
curated disease alternatives remain visible; no phenotype or inheritance is
selected as the patient's interpretation. Missing gene/disease/inheritance
contexts remain non-evaluable, with their available source facts preserved.
The report covers population evidence only, not the complete ACMG classifier.

From evaluator 2.3 (2026-11-24), `lc_lof` and `lof_flag` are functional annotation
warnings rather than automatic population-quality failures. This allowlist is
used for root and cohort flags, numerical criteria, local qualified absence and
historical non-cancer sources. Original flags remain in the public evidence;
`ANNOTAZIONE LoF gnomAD` warnings are retained in worksheet outcomes, automatic
views and transferred notes. Unknown flags, failed FILTER values,
coverage, count/ancestry checks and VCEP applicability requirements retain their
existing gates. Functional annotations do not supply missing counts or qualify
absence without its independent source, normalization and coverage checks.
PVS1 and molecular evidence are not recalculated or changed by this exception.
The distinction follows [LOFTEE's annotation/filter description](https://github.com/konradjk/loftee#flags).

The seven public cached alleles in `lof_flags_20261124.json` are local policy
replays, not independent clinical reference classifications. In the full set of
available gene/disease contexts for those alleles, five variants gain at least
one evaluable population criterion and four satisfy BA1. MITF
GRCh37 chr3:69843537 G>A remains blocked by `not_called_in_exomes`.
The evaluator 2.3 replay also left PMS1 chr2:190670539 T>TA blocked by LCR;
the regional policy below now enables BA1 for that public allele.

From evaluator 2.4 (2026-11-24), `lcr` (low complexity) and `segdup`
(segmental duplication), case insensitive, are regional warnings for BA1/BS1.
This is a local quality-handling policy, not a new VCEP threshold or a claim
that these loci have verified mappability. Root and dataset flags remain in
the evidence. Failed/missing FILTER, unreliable data, invalid counts and unknown
flags still block use of those datasets. Source-pinned VCEP requirements remain
unchanged; no cohort counts are pooled or invented. Local coverage handling is
updated by evaluator 2.5 below.
`REGIONE COMPLESSA gnomAD` warnings appear in criterion reasons and transferred
notes, including historical APC/BRCA sources. Required VCEP reviews still apply.

PM2 cannot activate when either regional flag is present in the root or any
dataset. Provisional quantitative rarity and qualified absence receive an explicit
explanation: reliability of allele detection in the locus is undocumented;
adequate coverage alone does not demonstrate mappability or reliable absence.
There is currently no mapping-validation input or automatic override of this
guard. BRCA's historical absence-only rule still returns `NOT_MET` if an allele
is observed in a required cohort; regional flags cannot turn absence into `MET`.
This distinction follows the technical concerns described by
[gnomAD v4.1](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/),
particularly unstable indel estimates in low-complexity/duplicated regions;
gnomAD does not prescribe this application's exact local activation policy.
The checks use existing cached facts, with no additional acquisition or PVS1
recalculation. Export integrity checks verify arithmetic and consistency, not
clinical validation of variants or the local policy.

From evaluator 2.5 (2026-11-24), quantitative PM2 first compares its metric and
threshold using valid source counts. This preliminary pass retains identity,
release, FILTER, unknown-flag/unreliable-data, minimum AN, ancestry, source and
numeric VCEP requirements, but postpones coverage and regional-flag gates.
A numerical `NOT_MET` is returned directly with its metric, population and
AC/AN; low coverage or LCR/segdup cannot turn this exclusion into `NOT_EVALUABLE`.
A provisional `MET` must still pass the usual coverage and locus-reliability
checks before activation. A failed activation check explains that the numerical
threshold was met and identifies the remaining quality problem. No provisional
result is transferred as evidence. Qualified absence and BRCA's paired absence
route retain their independent coverage/normalization/source requirements.
`calcolo.frequency_before_quality` and the worksheet preserve the preliminary
outcome and whether activation quality checks were required. No synthetic AN or
frequency is created.

For BA1/BS1, explicit inadequate local site coverage is now a warning rather
than a dataset exclusion. The existing local limits (20x and 80% at >=20x) are
unchanged and measured values remain in evidence. `COPERTURA gnomAD` warnings
retain measured values and recorded limits in the worksheet, automatic views,
transferred notes and report. A high valid frequency can support BA1/BS1 despite
this warning. Failed FILTER, invalid/insufficient counts, unreliable observations,
VCEP exceptions/source review and explicit VCEP coverage/depth/scope requirements
remain guarded. This is a local operational policy, not an additional VCEP rule.

Evaluator 2.5.1 (2026-11-24) also preserves PM2 `NOT_MET` outcomes reached through
a source-rule condition before a frequency is computed. A verified count-based
exclusion from a usable cohort takes precedence over provisional rarity in
another cohort; it is not discarded for having `value=null`. The selection is
labelled `COHORT_RULE_CONDITION_EXCLUDES_PM2`, rather than a highest-frequency
comparison. DICER1's `maximum_population_ac=1` exclusions retain the observed
population, AC/AN and limit in `calcolo.failed_condition`, the worksheet and
`dati_confronto`. The AF comparison value remains null; no zero frequency is
invented. FILTER/count/ancestry validation, source pinning and all activation
checks remain in force. All 15 public DICER1 replays identified by the full-run
comparison now yield PM2 `NOT_MET` (including cases with an unusable second
cohort); these are technical replays, not new
clinical reference classifications. FANCB scope handling is unchanged.

Policy labels are criterion-specific: general BA1 ACMG/ClinGen is distinguished
from local BS1/PM2 presets even when both occupy the same selected profile.
VCEP IDs, versions and sources remain explicit. Saved overrides derived from a
VCEP are labeled as personalized, rather than unchanged VCEP rules.

For numerical criteria the report separates the comparison value (FAF95,
confidence bound, AF or count) from the observed population AF and its selected
AC/AN. Source dataset counts are separate from the counts actually used in the
comparison. Original coordinates and the queried assembly/allele are retained;
historical APC/BRCA source alleles, cohorts, coverage and outcomes remain separate.

When the only Joint filter is `discrepant_frequencies`, the local acquisition
policy compares the highest evaluable value of the criterion's metric across
exomes and genomes. The selected cohort, ancestry and AC/AN are kept together;
FAF95 is never replaced by raw AF. `calcolo.frequency_selection` retains both
cohort outcomes and rejection reasons. The discrepancy remains visible in
`motivo`, the classification panel and the transferred criterion note. Original
Joint flags remain in `dati_dataset`. Pinned VCEP datasets and joint count or
genotype constraints are not replaced. For discrepancy alone, PM2 can confirm
rarity only when both cohorts are evaluable; an evaluable high frequency can
rule it out. This is a
local handling policy, not an additional rule attributed to a VCEP.

For provisional PM2, when a component has explicitly inadequate measured coverage,
the other cohort can support activation if it independently has adequate coverage
and passes all criterion-specific quality, count and ancestry requirements.
Joint counts are not reused as that cohort's denominator. Missing or malformed
coverage is not treated as a measurement. A pinned source or combined-count
requirement is not replaced. An observed contradiction to rarity in an excluded
cohort cannot be hidden by the switch. The warning is retained in the worksheet,
automatic views, transferred note and exported reason with the prefix
`COPERTURA gnomAD`. The selected source and excluded cohort are audited in
`calcolo.frequency_selection`; a concurrent discrepancy warning is retained
separately. BA1/BS1 and the preliminary PM2 pass do not exclude a cohort solely
for local low coverage (`trigger=COVERAGE_WARNING_ONLY`, `coverage_excluded=[]`).
The public EXO1 GRCh37 chr1:242045275 C>T replay now uses exomes FAF95 0.97530992
(NFE AC/AN 1059731/1084822), satisfies BA1, supersedes BS1 and does not satisfy PM2.
No saved patient classification is changed by replay.

Non-evaluable cohort selection includes each cohort's rejection reason directly
in `motivo` and in the worksheet. Coverage failures show measured mean depth and
the fraction of samples at >=20x against the recorded minimums; missing values
are not replaced by defaults. A failed AS_VQSR check is identified as a variant
call quality failure, with missing coverage stated separately. For the EXO1
insertion GRCh37 chr1:242048514 G>GTAAATAAATAAA, the message identifies exomes
failing AS_VQSR with unavailable coverage, and genomes with 66.02% at >=20x
against the local 80% minimum (mean 22.96x). Evaluator 2.5 uses the PASS genomes
with a coverage warning: BA1 is met (AMR FAF95 0.14965343, AC/AN 2308/14898), BS1
is superseded and PM2 is not met. Failed exomes remain excluded and their reason
is retained in `calcolo.frequency_selection.candidates`.
[gnomAD AS_VQSR filtering documentation](https://broadinstitute.github.io/gnomad_qc/api_reference/v4/variant_qc/final_filter.html).

The public RET GRCh37 chr10:43595836 A>AT replay also uses PASS genomes: BA1
FAF95 0.48810452 in SAS (AC/AN 2325/4602) is met, BS1 is superseded, and PM2's
upper-bound metric 0.5174415604357041 exceeds the local 0.0001 threshold.
Genome coverage 78.611475% at >=20x versus the unchanged local 80% minimum
is a warning, alongside LCR and the exome/genome discrepancy. Exomes fail
`InbreedingCoeff` and remain excluded. These are technical policy replays,
not independent clinical classifications.

For covered absence, AF/AC/AN and numerical frequency thresholds stay null.
The report records normalization, supporting cohort, regional mean/minimum
depth, minimum fraction at >=20x, complete position counts and rejection reasons.
Sufficient regional coverage alone does not imply that absence qualification
or a VCEP's requirements were met. Incomplete historical acquisitions are
unknown, not reported as observed alleles or proven absence.

## Validation limits

The five public MYH7 references compare expert population **criterion codes**
against the captured data, preserving source/data dates and release differences.
They do not validate historical strength assignments, entire clinical
classifications or every executable VCEP. Current reference replay contains
four concordant cases and one discordant case; none is
silently omitted. SDHAF2/RAD50 covered-absence replays test the local policy on
public data, without attributing independent clinical expert classifications.
The previously blocked MYH7 p.Lys1459Asn now yields BS1 with a discrepancy
warning. Its captured public reference and source data are unchanged.

Integrity checks verify row completeness, activation flags, observed AF versus
AC/AN, positive numerical comparisons, absence without fabricated denominators,
and correlated positive criteria within a context. They are technical checks,
separate from clinical validation. The standalone HTML needs a modern browser
with `DecompressionStream`; CSV and compressed JSON remain available separately.
