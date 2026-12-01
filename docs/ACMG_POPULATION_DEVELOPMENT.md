# ACMG population frequencies: implementation plan

## Delivery checklist

- [x] Reuse the exact-allele gnomAD acquisition/cache without changing VCF, pipeline or sample-sheet structures.
- [x] Add a pure BA1/BS1/PM2 evaluator, independent of experimental Priority scores.
- [x] Load reviewed, versioned thresholds for an exact HGNC gene, disease identifier and inheritance mode.
- [x] Use official Joint Grpmax FAF95 for BA1/BS1 and each profile's explicit PM2 metric, including exact upper confidence bounds.
- [x] Preserve AD, AR, XL, XL dominant and XL recessive contexts; reject X-linked evaluation in PAR.
- [x] Embed the shared evaluator in the three criterion tabs, with explicit transfer to the worksheet.
- [x] Plot source AF for exomes/genomes/Joint with ancestry columns side by side within each dataset, short labels/full-name tooltips, active profile thresholds and criterion-specific quality tooltips. Historical cohorts retain their own releases; missing AF is never plotted as zero. The compact chart uses evaluated source facts without fetching or changing saved criteria.
- [x] Save the evidence/policy snapshot and reject outdated or forged imports.
- [x] Deduplicate public profiles/source snapshots across runs, with indexed compact heads and bounded profile caches.
- [x] Test synthetic clinical boundaries, incomplete data, context isolation, persistence and browser interaction.
- [x] Remove the generic HELPER 2,000-allele guard from local and VCEP rules; retain explicit source minima, valid positive denominators and confidence bounds. Treat AS_VQSR/VQSR/RF, AC0 and InbreedingCoeff as explicit local-policy warnings in criteria, charts and audit evidence.
- [x] Use the highest measured dataset total AF for local-standard and ambiguous Lynch PM2, with ancestry exceedances as non-blocking criterion/report warnings. The chart represents threshold comparisons with dot position and color, reserving symbols for quality issues. Retain explicit VCEP ancestry/FAF/CI/count rules and the separate covered-absence route.
- [x] Share one styled tooltip across chart quality icons, population labels and clickable AF dots. Support hover, focus, click, Enter/Space, Escape and outside-click dismissal; keep details readable when the chart scrolls on narrow screens.
- [x] Isolate chart tooltips from the shared evidence-tooltip manager, including in the app shadow root. Plot background, headings and threshold lines do not open tooltips. Keep the current criterion, measured value, threshold and source counts in view; collapse other criteria, calculations, extended warnings, sources and threshold editing. Keep blocking reasons visible and remove repeated generic explanations and raw configuration JSON from the panel.
- [x] Embed PM2/BA1/BS1 evaluation in the criterion sheet: merge evaluated status/strength and quality warning into its main title; retain activation controls, collapse editable source/notes, then show measured data and the chart. Show VCEP provenance only in the dialog header. Standalone evaluators retain their own heading and provenance.
- [x] Keep fixed population columns and a 1,000 × 224 px chart canvas even without AF. Empty slots do not add source observations or quality failures for unreported populations. Each cohort shows “Variante not found” for documented absence, “AF non disponibile” for a present record without frequencies, or “Dati non disponibili” for acquisition failures; missing AF is never drawn as zero.
- [x] Preserve configured AF reference thresholds even when PM2 uses covered absence. Verified absence with adequate regional coverage is clean source quality for all three criteria; missing AF/AN alone does not add a warning. Joint needs adequate coverage in both components. Retain actual FILTER/flag, incomplete-coverage and historical subset-applicability issues. Clinical outcomes and missing source counts remain unchanged.
- [x] Import the real CSpec catalog: 130 rule sets, 127 documents, 137 genes; preserve population text, conditions, release states and source fingerprints.
- [x] Enable 153 source-pinned VCEP profiles (149 compiled profiles plus four published Lynch profiles) and guarded general BA1 for genes outside VCEP/exception coverage.
- [x] Complete MYH7 HCM/DCM population profiles as a reusable reference: upper-CI PM2, AC/AN routes, source provenance and public reference replay.
- [x] Reconstruct missing FAF95 conservatively from Joint ancestry counts, with explicit origin, Poisson method and precision-aware threshold checks.
- [x] Add editable local BS1/PM2 defaults and versioned settings shared by exact gene–phenotype–inheritance context.
- [x] Inventory all 130 rulesets with implementation priorities and blockers; implement the first eleven additional SCID/metabolic/platelet/glaucoma profiles.
- [x] Implement seven more sarcomere cardiomyopathy specifications: eight exact AD profiles, with TNNT2 HCM/DCM, gene-specific BS1 and independently verified upper-CI/count routes.
- [x] Translate all 127 rulesets compatible with the nuclear germline engine, with source exceptions, count/coverage conditions and alternative strengths; suspend ambiguous criteria explicitly.
- [x] Connect cached SNV site coverage to Joint source gates; retain separate exome/genome coverage releases in the audit and worksheet, without a fabricated Joint mean or additional network calls.
- [x] Acquire APC/BRCA historical non-cancer cohorts with exact-allele projection and shared isolated cache; evaluate BRCA cohorts separately and require both lookups plus independent region coverage and source review for paired-absence PM2.
- [x] Add a separate local PM2 covered-absence route with complete per-base coverage and qualified indel normalization, without fabricating AF/AN or bypassing VCEP numerical requirements.
- [ ] Import Orphadata epidemiology and supplementary GeneReviews/literature provenance, with reviewed disease mappings.
- [ ] Add a reviewed prevalence-to-threshold workflow with distinct AD/AR/XL models, penetrance and heterogeneity.
- [ ] Acquire sex-stratified data and allele/site callability or all-sites AN where required.
- [x] Integrate population results into automatic classification and run-table summaries while retaining the existing PVS1 computation cache.
- [x] Start real-variant validation with five public MYH7 reference cases, retaining discordance and non-evaluable outcomes.
- [ ] Expand representative real-variant validation to every executable VCEP profile.

This delivery includes the evaluator, API, worksheet UI, audit trail and a bundled
real CSpec snapshot rechecked on 2026-11-18–19. There are 153 exact-context
profiles with executable, source-pinned translations, including four published
Lynch profiles and six other independently verified published documents. The complete
[VCEP TODO](ACMG_POPULATION_VCEP_TODO.md) records priorities, current coverage and
remaining data/model requirements. Installed profiles can still have suspended
criteria, unimplemented alternative routes or missing required source data.
Only released sources or independently verified published snapshots produce
executable profiles. See the [VCEP import and non-VCEP
policy](ACMG_POPULATION_VCEP_IMPORT.md) for exact coverage and limitations.
The [MYH7 reference implementation](ACMG_POPULATION_MYH7_REFERENCE.md) documents
the reusable algorithm, conservative decisions and reproducible public-case results.
See [missing FAF95 reconstruction](ACMG_POPULATION_MISSING_FAF.md) for the new
count-based route and its precision/data requirements.

For genes outside every catalogued VCEP gene and the seven genes on the known
ClinGen BA1 exception list, the general BA1 rule (>0.05, AN >=2,000) uses official
Joint Grpmax FAF95 under the 2025 guidance. The entire exception genes are excluded
conservatively, so no assembly/liftover guess can miss a listed allele. BS1 and PM2
now have explicit local defaults (>0.01 FAF95 and <=0.0001 maximum measured total AF
across evaluable exomes, genomes and Joint), with
manual saving for the exact gene–phenotype–inheritance context. These are local
configuration presets, not universal clinical thresholds. VCEP profiles remain
the initial choice when executable; explicit saved overrides take precedence.
See [local thresholds](ACMG_POPULATION_LOCAL_THRESHOLDS.md) for editing, exceptions,
persistence, reset and audit behavior.
The background queue retains its durable PVS1 results. Automatic classification
and run-table summaries combine those results with current cached population
facts and the exact reviewed profile, without repeating molecular analysis.

## AN and source quality review (2026-11-25)

The generic HELPER 2,000-allele gate is removed from 116 compiled VCEP profiles,
the four published Lynch profiles and the local BS1/PM2 preset. This does not
remove explicit criterion-specific source minima, the ClinGen general BA1
minimum, confidence calculations, required ancestry data or the separate
covered-absence checks. Small AN alone is not a quality warning; missing,
non-positive or incoherent AC/AN/AF remains non-evaluable.

Under the user's explicit local policy, AS_VQSR/VQSR/RF, AC0 and
InbreedingCoeff are warnings for PM2/BA1/BS1. They do not change the numerical
comparison or prevent transfer. The affected chart dataset has a yellow
triangle; criterion outcomes and applied worksheet criteria have a warning
symbol. Unknown/malformed FILTER values, invalid counts and other independent
requirements still block. AC0 alone is not converted to reliable absence.
Raw FILTER lists, full warning explanations and the local-policy qualification
remain in the evidence and reports. Long worksheet notes use a summary within
the existing 1,000-character limit; full evidence is not truncated.
The [gnomAD variant QC documentation](https://gnomad.broadinstitute.org/news/2023-11-gnomad-v4-0/)
describes the v4 VQSR, AC0 and excess-heterozygosity filters. Existing LoF
annotation warnings, regional flag handling, measured coverage checks and
guarded independent-cohort selection retain their previous behavior.

## Runtime flow

Opening BA1, BS1 or PM2 reads existing gnomAD data without a network request.
`Acquisisci dati gnomAD` can fill a missing cache entry through SourceManager.
Thresholds and population evidence posted by the browser are ignored: only the
server registry and the existing exact-allele source adapter are used.

Population diagnostics (2026-11-23): explicit acquisition now also resolves a
valid GRCh37 allele when its GRCh38 projection is not yet cached. Offline reads
remain local and reject attached target facts without a verified projection.
The panel distinguishes unqueried data, projection failures, absent records,
missing/invalid AC/AN/AF, advisory/unknown filters (including their names), quality flags
and inadequate coverage. A missing release no longer masks an acquisition error.
Compact API responses retain presence and QC facts; source lookup coordinates
and independent regional coverage are shown and archived with public evidence.
Acquisition timestamps alone do not invalidate the evidence digest.

The public RAD50 replay `GRCh37 5:131944411 G>GAGAA` maps to
`GRCh38 5:132608719 G>GAGAA`. Its cached gnomAD v4.1.1 lookup is `NOT_FOUND` in
all three products. Regional mean depths are approximately 29.55x (exomes) and
31.12x (genomes), but the GraphQL result supplies neither AC/AN nor AF/FAF.
Under the quantitative route this cannot provide a frequency bound: coverage
is not an all-sites denominator and an absent record does not establish AF=0.
The new local covered-absence route qualifies this allele using its cached
NCBI normalization and complete regional coverage, yielding PM2_Supporting
while retaining null AF/AN. See [PM2 dual routes](ACMG_POPULATION_PM2_DUAL_ROUTE.md)
for scope, policy, source checks and the SDHAF2 genome-only public replay.
The fixture preserves the actual November 2026 acquisition dates and contains
only public source facts, with no patient or sample identifiers.

The shared panel shows all three outcomes, the metric, threshold/operator,
population and AC/AN. Transferring an outcome replaces BA1/BS1/PM2 in the current
draft. Saving remains explicit. Changing the strength converts that assertion
to manual evidence and removes its evaluated-evidence token.

At save, the server reevaluates cached data and the current profile and checks
code, strength and evidence digest. The persisted assessment contains
`population_evidence`: immutable public-object references, release, outcomes and
digest. The shared archive retains the complete policy and source snapshot once.
Old inline snapshots remain readable. Full API responses resolve the objects;
the worksheet requests compact responses and loads only the facts it displays.
Loading a worksheet compares that snapshot with current data/policy and marks
changed evidence for review. Cache retrieval timestamps do not invalidate it.
Population changes do not enter the molecular PVS1 input signature.
Saved local threshold changes also invalidate evaluated population evidence,
without entering that molecular signature.

See [storage optimization and migration](ACMG_STORAGE_OPTIMIZATION.md) for the
shared archive location, backup/portability requirements and reproducible benchmark.

Automatic run-table summaries refresh population evidence on every read. A
request-local reader acquires each exact allele's cached packet once across
disease/transcript contexts; this path never fetches external data, writes user
classifications or issues PVS1 save tickets. The durable automatic cache remains
molecular-only, so population data/policy changes immediately affect the next
automatic response without invalidating PVS1. The response retains compact
BA1/BS1/PM2 outcomes, profile identifier and evidence digest; explicit worksheet
save reevaluates and archives the full evidence through the existing audit path.
Missing profiles/releases produce no population criterion. Invalid registries
flag review while retaining available molecular evidence. Benign/pathogenic
conflicts use the same worksheet combination rules.

Browser detail revisions track allele evidence and registry file revisions
separately from PVS1. Newly acquired gnomAD facts refresh automatic views;
retrieval timestamps alone do not. Older in-flight responses cannot replace a
newer population-based classification.

Saved user worksheets keep precedence. Their population stale check remains
authoritative when loaded/saved or opened through the automatic detail endpoint;
compact saved table heads do not yet carry the evidence revision needed to mark
these worksheets stale directly in the run table. This is a remaining step.

Focused regression tests: `tests/test_acmg_population_automatic.py` covers
context isolation, source/policy changes, molecular cache reuse, table refresh,
conflicts, explicit audited saving, unavailable molecular data and invalid
registries. Browser navigation/worksheet checks also cover population refresh.

## Local rule registry

With no override, the bundled VCEP/general policy is active. Set
`HELPER_ACMG_POPULATION_RULES` to use an authoritative JSON registry managed on
the server instead. The root
object has `schema_version: 1` and a `profiles` list. An empty list is valid.
This explicit registry replaces the bundled policy; an empty list also disables
the general BA1 fallback. Multiple profiles matching the same context are an error; the evaluator never
chooses the most favorable profile or inheritance mode. An explicitly configured
external registry also disables the local threshold editor and saved overrides.

Each profile requires:

| Field | Meaning |
| --- | --- |
| `id`, `source`, `version` | Stable profile identifier and auditable source/version |
| `gene`, `disease` | Exact HGNC CURIE and disease CURIE; no label matching |
| `inheritance` | One of `AUTOSOMAL_DOMINANT`, `AUTOSOMAL_RECESSIVE`, `SEMIDOMINANT`, `X_LINKED`, `X_LINKED_DOMINANT`, `X_LINKED_RECESSIVE` |
| `validated` | Must be `true`; this records review of the installed policy, not an endorsement inferred by software |
| `gnomad_releases` | Nonempty list of releases reviewed for the profile |
| `criteria` | One or more of `BA1`, `BS1`, `PM2` |
| `parameters` | Optional epidemiological inputs and individual citations, retained unchanged for audit |
| `excluded_alleles` | Optional exact `assembly\|chromosome\|position\|reference\|alternate` strings; any match blocks transfer pending review |

Every criterion requires `threshold` (a fraction, or integer for AC/GENOTYPES), `operator`,
`metric`, `minimum_an` and `strength`. The minimum AN is explicitly configured
from the reviewed policy; no clinical minimum is inferred from Priority.

| Criterion | Supported policy |
| --- | --- |
| BA1 | `FAF95`, `AF_POPMAX`, `AF_LOWER_CI` or `GENOTYPES`; `>` or `>=`; `STAND_ALONE`; documented exception check |
| BS1 | `FAF95`, `AF_POPMAX`, `AF_LOWER_CI`; `>` or `>=`; `STRONG` or source-specified `SUPPORTING` |
| PM2 | `AF`, `AF_GLOBAL`, `AF_UPPER95`, `FAF95` or `AC`; `<` or `<=`; `SUPPORTING` |

`AF` requires explicit nonempty `populations`. `AF_UPPER95` additionally requires
confidence `.95` (or explicitly labelled bilateral 95% endpoint `.975`), method `CLOPPER_PEARSON_ONE_SIDED`, selection
`HIGHEST_OBSERVED_AF`, and `excluded_populations_require_absence`. Explicit
`population_aliases`, `optional_absence_populations` and `count_routes` are
supported. Count routes require all observations in a single ancestry and are
cross-checked against the upper bound. No gene identifier is hardcoded in this
algorithm. Each new VCEP needs its own reviewed recipe and applicability checks.

Optional `minimum_ac` imposes a minimum count in the source population supporting
FAF95. `maximum_threshold` and `maximum_operator` preserve upper boundaries of
frequency bands (e.g. PTEN BS1 Strong). Optional `maximum_homozygotes` and `maximum_hemizygotes` impose additional
genotype limits. Missing required counts mean `NOT_EVALUABLE`. A rule marked
`requires_sex_specific: true` with explicit `sex: XX/XY` requires measured,
reconciled sex totals and relevant ancestry strata; it never uses total AF.
These constraints are additional checks, not universal healthy-control or BS2
assertions. MYH7's four explicit AC/AN routes are supported; other source-specific
alternative routes are represented explicitly in `alternatives`. Upper frequency bands are not supported
for `AF_UPPER95` and are rejected rather than ignored.

The registry rejects PM2/BS1 thresholds without a grey zone and a BS1 threshold
at or above BA1. It does not calculate thresholds from prevalence, set default
penetrance, divide BS1 by ten to create PM2, or silently map a disease synonym.
The test module contains synthetic policy examples, explicitly unsuitable for
clinical use.

## Evaluation boundaries

- Joint is required. Separate exome/genome data are retained for consistency
  checks; no synthetic combined count or maximum-FAF fallback is constructed.
- Unknown filters/quality flags, invalid AC/AN/AF, unreliable calls,
  unsupported alleles or unreviewed releases cannot activate a code.
  Recognized AS_VQSR/VQSR/RF, AC0 and InbreedingCoeff filters are warnings under
  the explicit local policy and do not certify that the source passed gnomAD QC.
  Recognized functional LoF annotations are warnings; LCR/segdup are warnings
  for BA1/BS1 and prevent PM2 activation. Quantitative PM2 excludes numerical
  non-rarity before checking activation coverage/locus reliability. Local site
  coverage is advisory for BA1/BS1; explicit VCEP coverage remains mandatory.
  The local 80% threshold is unchanged. See the versioned
  [flag policy and report](ACMG_POPULATION_REPORT.md).
- FAF95 must refer to its own source population and have coherent AC/AN/AF and
  sufficient AN. It is not paired with the population having the highest raw AF.
  When the official FAF is null, a separately labelled Poisson reconstruction
  can use the full eligible Joint ancestry table. Source values are not overwritten;
  incomplete counts or threshold ambiguity at Hail's 1e-6 precision remain non-evaluable.
- Overlapping gnomAD aggregate and XX/XY strata are preserved in the audit source
  but excluded from disjoint ancestry calculations. Duplicate ancestry rows fail.
- AF-based PM2 requires adequate data in every population specified by its
  profile and checks both global and population AF. A separate dataset
  contradicting rarity blocks transfer pending review. Explicit FAF-based PM2
  (e.g. VHL) uses official Joint Grpmax FAF95 and its own population counts;
  missing FAF may use the guarded Poisson reconstruction, with the upper endpoint
  of its numerical interval for rarity. Raw AF fallback is permitted only when
  explicitly transcribed from that source (CTLA4, PIK3CD/PIK3R1, RUNX1).
- Upper-CI PM2 uses the ancestry with the highest observed AF; ties use the more
  conservative upper bound. Explicit required/excluded groups and reconciled
  Joint counts are mandatory. Missing/small cohorts or potentially relevant
  excluded-group observations require review; FAF95 is never an upper-CI substitute.
- Zero FAF95 does not demonstrate absence. A missing GraphQL allele or regional
  coverage alone cannot activate PM2. Evaluating recorded AC=0 additionally needs
  explicit trusted all-sites/allele-callability evidence, source and coverage;
  the current GraphQL adapter does not manufacture these fields.
  A source explicitly defining rarity using FAF95 may use zero FAF with coherent
  observed allele counts, but this does not establish absence.
  BRCA's source-specific paired absence route is documented separately in the
  [non-cancer implementation](ACMG_POPULATION_NON_CANCER.md): it does not require
  or manufacture a zero-frequency denominator and is blocked pending review of
  parent-cohort coverage applicability. Generic AC=0 guards are unchanged.
- For SNVs, SourceManager qualifies the existing per-product site coverage and
  supplies an ACMG-only `ALL_COMPONENTS` Joint view. Both exome and genome depth
  must independently satisfy the source's comparison (`>=20` or `>30`, for example).
  The Joint mean remains null; no depth weighting, count summing or cohort
  exclusion is inferred. This enables the existing PM2 gates for DICER1, ATM,
  PALB2 and HBB/HBA2 when all other conditions hold. gnomAD v4 uses v4 exome
  coverage and v3 genome coverage, with coverage and frequency versions retained
  separately. See the [official coverage queries](https://github.com/broadinstitute/gnomad-browser/blob/main/graphql-api/src/queries/coverage-queries.ts)
  and [gnomAD's explanation of genome coverage reuse](https://discuss.gnomad.broadinstitute.org/t/download-files-coverage-v3-has-genome-cov-gnomad-v4-has-only-exome-cov/793),
  checked on 2026-11-20. Site coverage cannot meet CDH1/RUNX1 gene coverage,
  prove male/female depth, qualify historical non-cancer subsets or verify
  unobserved alleles. Indel anchor depth is not promoted to full-allele coverage.
  The adapter cache, retrieval policy and durable molecular/PVS1 results are
  untouched; normalization copies only the small coverage facts and row headers.
- BA1 supersedes BS1. Evaluated conflicting benign/rarity outcomes cannot be
  transferred. Manually combining BA1/BS1 with PM2 raises a classification conflict.
- X-linked scope requires GRCh38 X outside PAR, calculated from the full REF
  interval. Since population evaluator 2.5.2, GRCh37 X alleles may use an existing
  unambiguous allelic projection: the adapter verifies the exact source and
  target alleles in its local projection cache, and the evaluator requires the
  target to match the gnomAD payload, parser, dataset and release. No projection
  is inferred from a GRCh38 packet alone and no network request is made.
  Original clinical coordinates, context, exclusion/review keys and covered-
  absence qualification remain bound to the original identity. The scope
  projection is retained in shared evidence, displayed in the criterion panel
  and exported under `calcolo.scope_projection`; cache retrieval timestamps
  do not affect its digest. PAR overlap, unverified/mismatching projections,
  unknown source FILTERs, sex-specific conditions and PM2 quality gates remain enforced.
  With the local FILTER-warning policy, the ten public FANCB replays recover
  three BA1 and one PM2; six absent alleles retain insufficient regional coverage.
  The additional BA1 retains an InbreedingCoeff warning. FANCB uses the configured general/local profiles,
  without introducing a gene-specific VCEP or changing thresholds. Structural
  alleles and alleles longer than 50 bases remain unsupported.

## Sources

- [ClinGen gnomAD v4 guidance, June 2025](https://www.clinicalgenome.org/site/assets/files/9445/june_2025_communication_to_clingen_vceps_from_clingen_vcep_review_committee.pdf)
- [ClinGen PM2 Supporting recommendation](https://clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf)
- [ClinGen Criteria Specification Registry](https://cspec.genome.network/cspec/ui/svi/summary)
- [gnomAD: population maximum AF versus Grpmax FAF](https://discuss.gnomad.broadinstitute.org/t/difference-between-popmax-in-the-vcf-and-popmax-grpmaxfaf-in-the-website/63)
- [Ensembl human pseudoautosomal regions](https://useast.ensembl.org/info/genome/genebuild/human_PARS.html)
- [Orphadata epidemiology](https://sciences.orphadata.com/epidemiology/)
