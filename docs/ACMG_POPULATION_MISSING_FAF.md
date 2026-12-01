# Missing FAF95: guarded reconstruction from Joint ancestry counts

The evaluator now uses official gnomAD FAF95 whenever present. When it is null,
it can reconstruct a **Poisson FAF95 interval** from the existing Joint ancestry
AC/AN table. Source packets and cached gnomAD values remain unmodified. Output
identifies each FAF as `GNOMAD` or `RECONSTRUCTED` and retains the method, input
counts, eligible/excluded groups, release, source revision and calculation version.

This extends every supported FAF95-based profile, including general BA1 and
MYH7 BA1/BS1. Gene/disease/inheritance selection and clinical thresholds stay in
their existing profiles. MYH7 PM2 continues to use its separate exact binomial
**upper** bound; this reconstruction does not replace it or create a universal PM2.

## Method and numerical limits

gnomAD uses Hail's Poisson filtering-allele-frequency calculation. For AC >1,
the continuous boundary is `qgamma(.05, shape=AC)/AN`. The implementation in
[Hail's pinned source](https://github.com/hail-is/hail/blob/1361ae083631a5da2f40cd75a43bc4d87399d65c/hail/hail/src/is/hail/experimental/package.scala)
finds a Poisson count-quantile crossing and steps in AF increments of **1e-6**.
AC <=1 is explicitly assigned zero by that method; this is not measured absence.
See also the [Hail FAF definition](https://www.hail.is/docs/0.2/_modules/hail/experimental/filtering_allele_frequency.html).

HELPER calculates a bracket of the continuous Poisson boundary using regularized
incomplete gamma inversion. It encloses the Hail result between the continuous
boundary minus 1e-6 and the boundary itself, with a small floating-point margin
and a floor at zero. This is a reconstruction interval for the **FAF point value**,
not a new frequency confidence interval. It deliberately does not claim to
reproduce the exact Hail rounded point or relabel a local value as official.

The maximum FAF is reconstructed across eligible ancestry groups. BA1/BS1 use
the lower endpoint to support a high-frequency assertion; FAF-based PM2 uses
the upper endpoint to support a low-frequency assertion. The entire interval
must agree with the threshold and any upper frequency band. If rounding could
change the conclusion, the criterion is `NOT_EVALUABLE`, with a request for the
official FAF. This is especially relevant to very small FAF-based PM2 thresholds.

## Required data and clinical guards

- The existing quality checks require valid PASS Joint data, consistent counts
  and no contradictory/flagged available exome or genome product.
- Reconstruction is reviewed for releases 4.1.0 and 4.1.1. The profile must also
  explicitly permit the acquired release. Raw AF alone or a global AC/AN pair is
  insufficient to reconstruct ancestry Grpmax.
  The [historical non-cancer adapter](ACMG_POPULATION_NON_CANCER.md) extends this
  to v2.1.1 and v3.1/v3.1.2 with source-specific population policy: five eligible
  groups (AFR/AMR/EAS/NFE/SAS), excluding MID. Cohorts stay separate; this does
  not enable historical releases for unrelated profiles.
- All six eligible groups must have valid counts: `afr, amr, eas, mid, nfe, sas`.
  The excluded groups are `ami, asj, fin, oth, remaining`, matching the
  [gnomAD v4 population policy](https://github.com/broadinstitute/gnomad_methods/blob/main/gnomad/resources/grch38/gnomad.py)
  and [ClinGen June 2025 guidance](https://www.clinicalgenome.org/site/assets/files/9445/june_2025_communication_to_clingen_vceps_from_clingen_vcep_review_committee.pdf).
  The acquired policy file SHA256 is retained in the calculation metadata.
- Unknown/duplicate ancestry rows and simultaneous `oth`/`remaining` aliases
  prevent reconstruction. Overlapping aggregate/sex rows are excluded by the
  evaluator and retained in source evidence. Counts must account for Joint AC;
  ancestry AN must not exceed Joint AN. No exome/genome counts are added together.
- The supporting population must satisfy the profile's minimum AN and AC.
  FAF-based PM2 additionally requires the minimum AN in every eligible group.
  Missing calls in an excluded group do not become verified absence.
- Present but invalid FAF, a present FAF without its supporting population, or
  unsupported population metadata is not repaired by silently replacing it.
  A null FAF with a valid ancestry hint can be reconstructed from the full table.
- Global AC=0 still needs trusted all-sites/allele-callability evidence for PM2.
  Neither a null lookup nor a calculated FAF of zero establishes absence.

These are software applicability guards. Clinical disease assumptions and VCEP
exceptions still apply; reconstruction does not establish them for a patient.

## Audit, automatic classification and interface

The panel labels the calculated FAF, its Poisson method and reconstruction
interval. Compact API responses retain this calculation; full evidence keeps
the original missing FAF. Automatic classification uses cached packets, with no
network requests or repeated molecular analysis. Explicit saving reevaluates
the evidence and archives the original counts and calculation together.

Changes in source counts, calculation version, profile, or a newly available
official FAF alter the evidence digest and mark saved evidence for review.
Browser module revisions are bumped so the origin and interval are visible.

## Verification

Independent numerical oracles use base R `qgamma(.05, shape=AC)/AN`. Regression
tests cover singleton behavior, count/type validation, official-data precedence,
eligible populations, founder exclusions, quality flags, minimum AN, incomplete
tables, precision-sensitive thresholds and bounded frequency bands.

The public MYH7 reference packets also test that official FAF values fall inside
the reconstructed envelopes and removing those values preserves transferable
population codes for the evaluable cases. For p.Arg403Gln, previously missing
FAF made BA1/BS1 non-evaluable; reconstruction now finds FAF=0 and those two
criteria are not met. Its PM2 result and the public-reference comparison totals
(3 concordant, 1 discordant, 1 non-evaluable) are unchanged.

Focused commands:

```bash
python -m pytest -q tests/test_acmg_population_faf.py \
  tests/test_acmg_population_statistics.py tests/test_acmg_population_myh7.py

HELPER_TEST_CLASSIFICATION_BROWSER=1 python -m pytest -q \
  tests/test_acmg_population_browser.py
```

This covers software correctness and a small public reference sample, not an
independent clinical validation of every profile or population dataset.
