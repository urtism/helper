# PM2: quantitative rarity and covered absence

Implemented 2026-11-23 in evaluator `helper-acmg-population-2.0`; local standard
profile version 1.1, covered-absence contract `helper-covered-absence-v1`.

## Policy and scope

PM2 under the configurable local standard has two distinct routes:

| Route | Required evidence | Numerical output |
| --- | --- | --- |
| Quantitative rarity | Valid allele-specific counts, ancestry completeness and the selected rule's quality, denominator and confidence-bound conditions | Actual AC/AN and the selected AF statistic |
| Covered absence | Complete negative exact-allele lookup, qualified allele representation and complete adequate regional coverage in at least one cohort | AF, AC, AN, confidence bound and numerical threshold remain null |

The second route returns PM2_Supporting. It does not manufacture AF=0, AC=0,
an all-sites denominator or an upper confidence bound. The user can edit the
quantitative threshold as before; this does not change the separate qualitative
absence policy. Both routes yield at most one PM2 criterion.

The local PM2 rule and its saved local thresholds use this route. InSiGHT
v2.0 also permits absence for the four published Lynch profiles. HELPER
documents exact-allele lookup and locus coverage for these profiles.
Executable VCEP rules retain their requirements. In particular, a VCEP's
upper-confidence-bound or population-denominator requirement is not bypassed
by this local rule. APC/BRCA historical non-cancer pathways remain separate.

ClinGen documents absence and rarity as alternative PM2 evidence in its
[standardized VCEP text, page 7](https://www.clinicalgenome.org/site/assets/files/6773/vcep_general_standardized_summary_text_v1-1.pdf).
The strength follows the
[SVI PM2 recommendation](https://www.clinicalgenome.org/site/assets/files/5182/pm2_-_svi_recommendation_-_approved_sept2020.pdf).
The coverage thresholds below are local operational policy, not universal
ClinGen thresholds or a replacement for a gene/disease specification.
gnomAD describes the distinction between coverage and exact all-sites AN in
its [v4.1 release documentation](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/).

## Qualification

The server qualifies the existing v4.1.1 main-cohort packet; it ignores any
client-provided conclusions. Qualification requires all of the following:

- Current adapter/parser, exact assembly/allele/release match, complete
  `NOT_FOUND` response, no acquisition error, partial result or quality flag.
- Joint, exome and genome product records consistently report `NOT_OBSERVED`,
  with no contradictory counts, ancestry observations or failed filters.
- A SNV, a multiple-nucleotide substitution (MNV), or a simple anchored insertion/deletion of at most 50 bases whose
  lookup representation is qualified by the exact source/target-bound cached
  NCBI contextual projection, or verified and normalized on a local indexed
  reference. Supplied projection coordinates alone are insufficient for indels.
  MNVs additionally require complete negative v4.1.1 lookups for every changed
  base as a separate SNV (unchanged internal bases are skipped, offsets retained).
  Missing, partial, mismatched or contradictory component records do not qualify.
  An observed component leaves the MNV not evaluable through this absence route:
  its frequency is not assigned to the complete MNV and phase is not inferred.
  Unequal-length complex delins remain outside this route.
- Coverage includes the SNV site or the full affected REF span and both
  anchors for an insertion. The 25-base flanks remain in the source summary.
- At least one cohort has complete per-base evidence over the required bases:
  minimum mean depth >=10x and complete expected/evaluated position counts.
  A minimum mean depth below 20x or a minimum fraction below 80% of samples at >=20x adds a warning.
  Explicit VCEP coverage requirements take precedence over the default.
  A regional average or aggregate `ADEQUATE` flag alone is insufficient.
  A legacy cache can still establish coverage when its entire wider interval
  passed. An insufficient legacy summary needs a new site-level measurement.

Exomes and genomes are checked separately. If only one cohort qualifies,
the criterion includes a warning for the other cohort. Counts and
cohort sizes are never summed or inferred. Genome coverage provenance remains
v3.0.1 and exome coverage v4.0, distinct from the frequency release v4.1.1.

This remains a coverage-supported local absence policy, not proof that every
possible alternate allele is detectable in every individual. Normalization and
coverage do not by themselves establish pathogenicity. Other source- or
variant-type-specific limitations still require their applicable specification.
An absent record supplies no variant-level PASS call; null filters are retained
as null rather than relabeled PASS. BS1/BA1 are not activated by this route.

## UI, storage and performance

The worksheet labels the selected route, supporting cohort, minimum regional
depth, coverage completeness and normalization evidence. It shows no numerical
frequency comparison for covered absence. The quantitative threshold editor
explains which route it changes.
PM2, BS1 and BA1 share a compact checklist for profile, lookup, dataset and
evidence. The first blocking step shows the reason. A separate review step
appears when the specification calls for a documented decision. The chart and
report use the same dataset outcomes.

`SourceManager` qualifies data once per request-local cached allele packet.
Normal browsing and automatic overlays perform no network request or cache
write. Existing projections are reused; optional indexed-reference checks avoid
whole-FASTA hashing. Complete negative lookups and region coverage are acquired
by the existing explicit gnomAD acquisition path.
Explicit acquisition also revisits an existing negative cache packet to fill
missing coverage or retry failed data according to the adapter's backoff.
The population evaluator requests only the main cohort, without an unnecessary
non-UKB subset request; complete cached data is reused by the source adapter.
MNV component lookups use one batch against the selected frequency database.
Browsing reads existing component caches only; explicit acquisition can fill
missing component lookups with the existing bounded batch adapter. Source facts
for each component are retained in the absence evidence and calculation, and
participate in evidence invalidation; acquisition dates alone do not. Component
quality warnings remain warnings on the criterion and affected chart dataset.

Qualification is bound to a digest of the source facts and the queried allele.
Changed counts, coverage, quality, policy or normalization invalidate the result.
Acquisition timestamps alone do not. Compact API responses retain supporting
cohort data and source qualification. Existing save validation reevaluates the
packet, rejects stale PM2 imports and archives the public source facts in the
shared immutable evidence store. No patient classification is saved merely by
opening or reevaluating the population panel.

## Public regression cases

`tests/fixtures/acmg_population/covered_absence_20261123.json` contains only
public source facts and original acquisition dates, with no patient identifiers.

| Original GRCh37 allele | GRCh38 lookup | Qualifying coverage | Local result |
| --- | --- | --- | --- |
| SDHAF2 11:61205856 A>AC | 11:61438384 A>AC | Genomes, 52/52 bases; minimum mean 30.537x; minimum fraction at 20x 0.9454. Exomes excluded as incomplete/low. | PM2_Supporting |
| RAD50 5:131944411 G>GAGAA | 5:132608719 G>GAGAA | Exomes and genomes, 52/52 bases each; minimum means 29.091x and 31.105x. | PM2_Supporting |
| PKD2 4:88979131 ATA>CTC | 4:88057979 ATA>CTC | Genomes, 53/53 bases; minimum mean 30.494x, minimum fraction at 20x 0.9655. Components 4:88057979 A>C and 4:88057981 A>C both not observed. | PM2_Supporting |

All cases retain null AF/AN. The MNV regression was added in evaluator 2.9.0
on 2026-11-26; it does not change explicit VCEP algorithms or numeric thresholds.
The component check addresses the representation issue described by the
[gnomAD MNV study](https://www.nature.com/articles/s41467-019-12438-5);
it supplies no haplotype-specific counts or inferred phase.
Automated tests cover the successful public
replays, SNVs, locally normalized indels, mismatched references/representations,
incomplete/low/foreign coverage, positive observations, source errors, VCEP
isolation, legacy overrides, automatic overlays, compact API responses,
immutable archive round trips, explicit save and stale-evidence rejection.
