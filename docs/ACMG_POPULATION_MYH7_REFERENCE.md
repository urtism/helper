# MYH7: reference population-profile implementation

The executable profile implements **BA1, BS1 and PM2**, using the official
[MYH7 VCEP GN002 v2.0 specification](https://cspec.genome.network/cspec/ui/svi/doc/GN002?version=2.0).
It is a template for translating other population profiles, not a complete MYH7
VCEP clinical classifier. Thresholds remain specific to each source and context.

## Exact scope and thresholds

The two contexts are HGNC:7577 with dominant hypertrophic cardiomyopathy
(MONDO:0005045) or dilated cardiomyopathy (MONDO:0005021). Other diseases or
inheritance modes do not receive these thresholds or the general BA1 fallback.
Reviewed gnomAD releases are 4.1.0 and 4.1.1.

| Criterion | Metric and inclusive threshold | Strength |
| --- | --- | --- |
| BA1 | Official Joint Grpmax FAF95 >=0.001 | Stand Alone |
| BS1 | Official Joint Grpmax FAF95 >=0.0001 | Strong |
| PM2 | Exact one-sided 95% upper AF bound <=0.00004 | Supporting |

BA1 supersedes BS1. A source population needs AN >=10,000. This is an explicit
conservative implementation of the source's small-cohort caution, not a newly
inferred clinical universal. PM2 must not use the lower FAF95 or raw AF alone.
Zero FAF95 is not measured absence; a missing allele lookup never activates PM2.
If official FAF95 is null, BA1/BS1 can now use the [guarded Poisson reconstruction](ACMG_POPULATION_MISSING_FAF.md)
from complete Joint ancestry counts. It is labelled separately, preserves the
source packet and leaves numerically ambiguous thresholds for review.

The source's epidemiological conditions remain visible in profile parameters
and the panel: BA1/BS1 prevalence <=1/300; PM2 prevalence <=1/500, maximum allelic
contribution 2% and penetrance >=50%, derived from Northern European studies.
The software does not establish these assumptions for every population or patient.
Clinical applicability still requires review. Other ACMG criteria and source-specific
rules for combining the full evidence set are outside this population delivery.

## Reusable calculation and data checks

`acmg_population_statistics.binomial_upper` calculates
`BetaQuantile(.95, AC+1, AN-AC)`, with analytic endpoint cases. It uses a regularized
incomplete-beta continued fraction and bracketed inversion, with no SciPy/runtime
dependency. Independent numeric oracles come from base R
`qbeta(.95, AC+1, AN-AC)`; a small-sample test also checks the exact binomial tail.
This is one-sided, not the upper endpoint of a two-sided 95% interval.
See [NIST exact binomial limits](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm)
and the source-linked [Confit-de-MAF calculator](https://www.genecalculators.net/confit-de-maf.html).

The policy selects the highest **observed AF** among `afr, amr, eas, mid, nfe, sas`.
Equal observed frequencies use the highest upper bound conservatively. Missing
required groups, invalid or duplicate ancestry counts, unknown ancestry IDs,
unreconciled Joint AC or ancestry AN exceeding Joint AN prevent evaluation.
Overlapping totals and sex strata (`XX`, `XY`, ancestry `_XX`/`_XY`) are excluded
from the calculation and retained in the original audit payload.

Required excluded groups are `asj, fin, remaining` (`oth` is an explicit alias).
Optional `ami` is also checked when present. A rarity-passing result with an
observation in those groups requires founder-effect review. The extension to
Finnish/Amish/remaining and the fail-closed group checks are documented
conservative implementation guards. An optional group with AC=AN=0 and AF=null
is recorded as having no calls, not interpreted as verified absence.

The source's four sufficient single-population routes are recorded separately:

| Maximum AC | Minimum AN |
| --- | --- |
| 1 | 120,000 |
| 2 | 160,000 |
| 3 | 195,000 |
| 4 | 230,000 |

All observations must occur in one ancestry for this table route. The exact CI
is always cross-checked; a disagreement requires review. The primary CI route
can pass without a matching table row, including observations in multiple eligible
groups. The v2.1.1 singleton shortcut is not transferred to v4.

Global AC=0 additionally requires explicit trusted all-sites/allele-callability
evidence and its source; the current GraphQL adapter does not invent those fields.
Non-PASS/flagged data cannot be rescued by a matching clinical reference label.

## Public reference replay

`tests/fixtures/acmg_population/myh7_reference.json` contains acquired public
gnomAD packets and the corresponding ClinGen eRepo assertions, with acquisition
date, assembly/allele, source URL, expert classification version, source criteria
and reported historical release. The adapter's current release label is retained
explicitly; historical and current data are not assumed identical.
Full source tables preserve the overlapping sex rows that revealed an ancestry
parsing bug during this validation.

| ClinVar variation ID / MYH7 variant | Expert population criterion | Current implementation | Comparison |
| --- | --- | --- | --- |
| 42900 / p.Arg787His | BA1 | BA1; FAF95 0.00194684 | Concordant |
| 164401 / p.Arg143Trp | PM2 Supporting | None; East Asian upper bound ~0.00014023 exceeds 0.00004 | Discordant |
| 42959 / p.Ala1128Thr | BS1 | BS1; FAF95 0.00033296 | Concordant |
| 43012 / p.Lys1459Asn | BS1 | BS1; highest evaluable cohort FAF95 (exomes), with `discrepant_frequencies` warning | Concordant |
| 14087 / p.Arg403Gln | PM2, historical strength | PM2 Supporting; upper bound ~0.00000402008, AC/AN route also satisfied | Concordant code |

The report compares **population codes**, not full clinical classifications or
historical strength assignments. The discordance remains evidence for review;
the fixture does not establish whether it is caused by a release change,
population selection or historical interpretation. Four matching cases do not
constitute independent clinical validation of the application.

Reproduce offline from the repository root:

```bash
PYTHONPATH=helper_next/src python scripts/validate_acmg_population_profiles.py \
  tests/fixtures/acmg_population/myh7_reference.json --output /tmp/myh7-validation.json

python -m pytest -q tests/test_acmg_population_statistics.py \
  tests/test_acmg_population_myh7.py tests/test_acmg_population_vcep.py
```

Expected report counts: `CONCORDANT: 3`, `DISCORDANT: 1`, `NOT_EVALUABLE: 1`.
Each case retains the selected profile, current release, source version, detailed
outcomes and evidence digest. Normal API saving archives the exact profile,
counts, CI method/version and outcome; source/profile changes mark it for review.
Automatic classification reuses the molecular cache and never refetches data.

## Applying this pattern to another VCEP

1. Import a released CSpec document and pin its population fingerprint.
2. Translate its exact gene/disease/inheritance contexts and thresholds into a
   reviewed recipe. Record epidemiological assumptions, exceptions, metric,
   strength, count routes and release restrictions explicitly.
3. Reuse existing generic metrics; extend and validate the engine when the
   source needs an unsupported condition. Never copy MYH7's cutoffs by default.
4. Test clinical boundaries, insufficient data, ancestry selection, source
   quality, absence, founder conditions and audited save/load invalidation.
5. Add public expert-reference cases with real source packets. Replay them with
   `validate_acmg_population_profiles.py`; retain discordances and unevaluable
   cases, explain limits, and review before extending coverage.

The compiler rejects changed source fingerprints and ambiguous contexts. The
tests rebuild the compiled artifact exactly from the catalog and recipes. Only
an explicit reviewed translation enables automation; imported prose alone does not.
