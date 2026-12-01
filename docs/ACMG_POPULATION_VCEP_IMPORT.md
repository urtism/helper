# Real VCEP population specifications and genes without a VCEP

## Installed source snapshot

Rechecked on **2026-11-18–19** from the official [CSpec summary API](https://cspec.genome.network/cspec/CriteriaCode/summary)
and its linked `SequenceVariantInterpretation` JSON documents:

- 130 rule sets from 127 documents, covering 137 HGNC genes.
- Full BA1/BS1/PM2 population text, strength descriptions, instructions, comments,
  exact gene/disease/inheritance identifiers, DOI, source version and release state.
- 149 compiled profiles from 123 source-pinned ruleset translations.
- Four additional Lynch profiles (MLH1, MSH2, MSH6, PMS2) use the separately
  pinned published v2.0 HTML and release histories: **153 executable profiles**
  in total. Their reopened current JSON records remain unchanged in this catalog.
  See [Lynch population implementation](ACMG_POPULATION_LYNCH.md).
- Eleven additional sources were rechecked against the official JSON on
  **2026-11-18**, with unchanged population fingerprints: ADA, DCLRE1C, IL7R,
  JAK3, RAG1, RAG2, PAH, GP1BA, GP1BB, GP9 and CYP1B1. The generated
  [VCEP TODO](ACMG_POPULATION_VCEP_TODO.md) covers all 130 rulesets and records
  priorities, unresolved contexts and data/model requirements.
- Seven cardiomyopathy sources were also rechecked on **2026-11-18**, with
  unchanged released v1.0 fingerprints: MYBPC3, TNNI3, TNNT2, TPM1, ACTC1,
  MYL2 and MYL3. They add eight exact AD profiles, including both HCM and DCM
  for TNNT2; the other six source documents specify HCM only.
- All 130 rulesets/127 documents were rechecked with unchanged population digests.
  Six additional reopened records (DICER1, MECP2, KCNQ1, SERPINC1, VWF AD/AR)
  use independently verified published HTML, release history, date, DOI, exact
  population text/instructions and inheritance contexts. Their JSON release
  states are preserved. Archived source fixtures allow offline verification.
- 127 of 130 rulesets have at least one executable context. GN001 is the general
  ACMG document, not a gene-specific VCEP. GN015 (mtDNA) and GN018 (somatic/mosaic)
  require dedicated models. An installed profile can have suspended criteria or
  require unavailable data; the TODO distinguishes these conditions.

Bundled files are under
`helper_next/src/helper_next/core/resources/acmg_population_*.json`:

| File | Purpose |
| --- | --- |
| `vcep_catalog` | Imported source specifications, structured contexts and population fingerprints |
| `vcep_recipes` | Explicit numerical translations pinned to an unchanged source fingerprint |
| `vcep_profiles` | Compiled executable profiles, linked to the exact catalog digest |
| `general` | General BA1 policy and the known exception-gene exclusions |

The transcription review checks software applicability and provenance; it is
not an independent clinical validation of HELPER or a VCEP endorsement of its
implementation. Regression coverage includes synthetic boundary cases and five
public MYH7 variants: three concordant population criteria, one discordant and
one non-evaluable due to source quality. See the [MYH7 reference](ACMG_POPULATION_MYH7_REFERENCE.md).
Broader clinical validation and real-case coverage of the other profiles remain outstanding.
For contexts lacking an executable profile, [editable local BS1/PM2 presets](ACMG_POPULATION_LOCAL_THRESHOLDS.md)
are now available and are labelled separately from VCEP specifications.

## Executable coverage

The generated [complete inventory](ACMG_POPULATION_VCEP_TODO.md) is authoritative
for individual rulesets and source links. The JSON profiles list exact executable
criteria and `unavailable_criteria`; a checked inventory row does not imply that
every criterion or alternative route is automated.

| Group | Implemented behavior | Remaining conditions |
| --- | --- | --- |
| RASopathies, PTEN, RUNX1, PALB2, ATM, ACADVL | Exact absence/count routes; global and ancestry conditions; source coverage and singleton exceptions; PTEN Supporting band | Verified absence/callability; coverage; ACADVL observed homozygotes require expert discussion |
| TP53, APC, CDH1, BRCA1/BRCA2 | TP53 global/conditional ancestry AF and MID exclusion; CDH1 99.99% CI; dedicated historical non-cancer acquisition; independent BRCA benign cohorts and paired-absence PM2 | TP53 allele-balance review; CDH1 gene coverage; BRCA parent-cohort coverage requires documented applicability review; unobserved APC still needs independent AN/callability |
| LDLR, MYOC, hearing loss | Exact AD/AR contexts, raw or FAF metric as specified, minimum AC/AN, Supporting bands | Source exception lists require a saved allele/context review; GN023 higher BS1 strength is suspended because the source says Very Strong |
| Immunodeficiency, metabolic, HHT, neuromuscular/LGMD | Global vs population counts, genotype limits, alternative BS1 strengths, HHT AC/AF routes, LGMD raw AF for AC 1–2 and upper CI for AC >=3 | Source exceptions, depth, founder observations and ambiguous source instructions remain explicit gates |
| X-linked | Male/female denominators from reconciled XX/XY rows, total-frequency rules where specified, combined homo/hemizygote routes | Missing sex rows/coverage cannot be inferred; GRCh38 non-PAR only |
| GCK / FOXN1 | Explicit SEMIDOMINANT profiles | Never selected for an AD/AR context; unreviewed filtered-call/bottleneck alternatives remain unavailable |
| MYH7, other sarcomeres, Lynch | Existing exact contexts, source-specific thresholds, upper CI/count routes and founder review | No borrowed gene thresholds or inferred diseases; see dedicated documentation |
| Retinopathy | Source-specific FAF/global AF, upper bands and PM2 conditions | PM2 rejected on preview/save if the other criteria classify the variant Benign |


These are exact disease identifiers from the source, not gene-wide thresholds.
No label/synonym matching, disease reassignment or preferred inheritance is
inferred. For example, the GCK source specifies semidominant inheritance and is
not silently mapped to AD. A supported AD interpretation without an executable
VCEP match may use the explicitly labelled local BS1/PM2 preset. Known VCEP genes
with an unsupported disease, mode, condition or unreleased source still do not
receive the general BA1 fallback.

FAF95 thresholds for benign criteria use the official Joint Grpmax under
[ClinGen's June 2025 guidance](https://www.clinicalgenome.org/site/assets/files/9445/june_2025_communication_to_clingen_vceps_from_clingen_vcep_review_committee.pdf).
Numeric thresholds are transcribed explicitly; no regex extracts a convenient
number from clinical prose. Earlier recipes explicitly document their conservative transition from observed AF
to Joint FAF95. New recipes preserve raw population AF or the required exact CI
when specified, rather than treating every benign metric as FAF95. gnomAD **4.1.1**
is enabled for reviewed v4 recipes; MYH7 also permits **4.1.0**. APC/BRCA keep
their historical non-cancer version contracts. A new release needs review.
The dedicated [APC/BRCA adapter](ACMG_POPULATION_NON_CANCER.md) now acquires
v2.1.1 non-cancer exomes and the actual v3.1.2 non-cancer genome patch separately,
with checked NCBI allele projection, isolated cache and source-level outcomes.
BRCA PM2 requires both complete absence queries, independent regional coverage
and a documented review of parent-cohort coverage applicability; no missing
record is turned into AC=0 or an invented AN.

For SNVs, cached exome/genome site coverage now reaches the Joint depth gates
without another source request. Both components must independently meet the
required cutoff; their depths and distinct coverage releases appear in the
worksheet and evidence snapshot. This is a conservative HELPER component check,
not a measured Joint mean. It enables existing PM2 routes for DICER1, ATM,
PALB2 and HBB/HBA2 when the remaining conditions are met. Gene coverage,
sex-specific coverage, indel coverage over the full allele and historical
non-cancer data remain separate requirements. Implementation and official
coverage provenance are documented in the [development contract](ACMG_POPULATION_DEVELOPMENT.md).

VHL, HNF1A and HNF4A explicitly define PM2 using FAF, so the evaluator preserves
FAF95 rather than substituting observed AF. IDUA PM2 uses observed AF with
adequate AN in all six specified continental groups and the global frequency;
this is a conservative executable route. Unknown required counts, inadequate
quality, missing FAF population or unverified absence remain non-evaluable.
Missing official FAF95 can now use the [guarded Poisson reconstruction](ACMG_POPULATION_MISSING_FAF.md)
from complete Joint ancestry counts, with distinct origin and numerical-precision
checks. Missing counts or ambiguous results still prevent evaluation.
Since 2026-11-25, recipes remove the additional generic HELPER 2,000-allele
guard. Criterion-specific minima explicitly stated in the source remain in
force, including the general ClinGen BA1 minimum. A rule with `minimum_an: 1`
requires a positive denominator, without adding a statistical sample-size gate.

MYH7 PM2 uses the exact one-sided 95% binomial upper bound in the ancestry with
the highest observed AF (threshold <=0.00004), not lower FAF95. The generic engine
also verifies its single-population AC/AN table. The source's gnomAD v2.1.1
singleton shortcut is not silently applied to v4. MYH7 thresholds are never
borrowed for other genes.

## Sarcomere cardiomyopathy tranche

The seven additional released documents independently specify BA1 FAF95
**>=0.001**, PM2 upper one-sided 95% exact binomial confidence bound
**<=0.00004**, and the same four sufficient single-ancestry AC/AN routes:
<=1/120000, <=2/160000, <=3/195000, <=4/230000. These numerical rules are
transcribed from each gene's source, not inferred from the MYH7 identifier.

| Gene | Source | Exact dominant contexts | BS1 FAF95 |
| --- | --- | --- | --- |
| MYBPC3 | [GN095 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN095?version=1.0) | HCM MONDO:0005045 | >=0.0002 |
| TNNI3 | [GN098 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN098?version=1.0) | HCM MONDO:0005045 | >=0.0001 |
| TNNT2 | [GN099 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN099?version=1.0) | HCM MONDO:0005045; DCM MONDO:0005021 | >=0.0001 |
| TPM1 | [GN100 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN100?version=1.0) | HCM MONDO:0005045 | >=0.0001 |
| ACTC1 | [GN101 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN101?version=1.0) | HCM MONDO:0005045 | >=0.0001 |
| MYL2 | [GN102 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN102?version=1.0) | HCM MONDO:0005045 | >=0.0001 |
| MYL3 | [GN103 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN103?version=1.0) | HCM MONDO:0005045 | >=0.0001 |

The existing generic exact-CI evaluator is reused. BA1/BS1 require AN>=10000
in the group supporting FAF; PM2 requires AN>=10000 in the ancestry with the
highest observed AF, choosing the larger upper bound for tied observed AFs.
This minimum implements the source caution conservatively. All ancestry counts
must reconcile with Joint; founder/remaining observations need review. The old
gnomAD v2.1.1 singleton route is not transferred to v4. The newly reviewed release
for these profiles is **4.1.1 only**; existing MYH7 release support is unchanged.

The source conditions are preserved per profile: Northern European derivation,
prevalence <=1/300 for BA1/BS1, and prevalence <=1/500, maximum allelic
contribution 2%, minimum penetrance 50% for PM2. They are not inferred from
ancestry labels or individual patients. MYL2/MYL3 specifically warn about
recessive HCM with unaffected heterozygotes: their new profiles only cover the
explicit AD context and retain this caution. Other contexts continue to use
the distinctly labelled local policy rather than borrowing a dominant VCEP.

Only population criteria are implemented; special PVS1 or combining rules in
these documents are outside this tranche. Real-variant clinical validation
remains on the TODO. Regression tests use synthetic counts to verify independent
gene thresholds, all eight context selections, upper CI/count routes, missing
counts/FAF, source conditions, local edits/reset and shared cached reads without
PVS1 reruns.

## First backlog tranche: source-specific thresholds

The following fractions were transcribed explicitly; comparisons apply to Joint
4.1.1 and exact AR contexts from the source. Only source-specific minimum AN
requirements are retained; the generic HELPER 2,000-allele guard is removed. For originally AF/MAF-based
benign criteria, FAF95 is the conservative metric adopted under ClinGen's June
2025 guidance; this is recorded in the profile rather than attributed to the old
specification. The root catalog retains the original metric/text.

| Gene | BA1 FAF95 | BS1 Strong FAF95 | PM2 Supporting |
| --- | --- | --- | --- |
| ADA | >0.00721 | >0.00161 | FAF95 <0.0001742; no homozygotes |
| DCLRE1C | >0.00346 | >0.00078 | FAF95 <0.00003266; no homozygotes |
| IL7R | >0.00566 | >0.00126 | FAF95 <0.00004129; no homozygotes |
| JAK3 | >0.00447 | >0.00100 | FAF95 <0.000115; no homozygotes |
| RAG1 | >0.00872 | >0.00195 | FAF95 <0.000102; no homozygotes |
| RAG2 | >0.00872 | >0.00195 | FAF95 <0.0000588; no homozygotes |
| PAH | >=0.015 | >=0.002 | AF <0.0002 |
| GP1BA | >=0.001 | >=0.0005 and <0.001 | AF <=0.0001114 |
| GP1BB | >=0.001 | >=0.0005 and <0.001 | AF <=0.00006517 |
| GP9 | >=0.001 | >=0.0007 and <0.001 | AF <=0.0000329 |
| CYP1B1 | >=0.05 | >=0.01 | AF <=0.0005 |

For SCID PM2, a missing Joint homozygote count prevents evaluation. Explicit
homozygote observations in the Joint ancestry table, separate exomes/genomes or
their ancestry tables prevent activation even if Joint reports zero. This is
not an inferred BS2 criterion. Source-specific bottleneck BS1 routes are recorded
as unimplemented and are not replaced by a naive raw-AF comparison.

For the five observed-AF PM2 profiles, all six continental groups require
valid counts and positive AN. CYP1B1 retains its explicit source AN>=2000;
the other four profiles have no additional HELPER minimum. All additional available ancestry AFs, including founder groups, and
the global AF are checked; AC must reconcile with Joint. A missing group,
unverified absence or a higher founder-group frequency cannot be diluted by the
global denominator. Explicit threshold overrides preserve these guards and the
metric, as well as the SCID homozygote condition.

Compilation uses the existing hash-pinned recipe pipeline and cached context
index. No runtime CSpec/ClinVar scans or new network calls are introduced;
automatic views reuse the existing allele packet and durable PVS1 results.
Synthetic regression cases cover boundaries, incomplete data, the genotype
guard, founder-group AF, missing-FAF reconstruction and overrides. Independent
real-variant clinical validation remains on the TODO for these eleven profiles.

## Genes without a VCEP

The default policy provides **general BA1 only**: FAF95 >0.05 with AN >=2,000 in
an eligible continental population, provided the gene is absent from the full
imported VCEP coverage and the known BA1 exception genes. The policy combines the
[ClinGen SVI BA1 recommendation](https://pubmed.ncbi.nlm.nih.gov/30311383/)
with the current Joint FAF guidance.

The [2018 ClinGen exception list](https://www.clinicalgenome.org/site/assets/files/3460/ba1_exception_list_07_30_2018.pdf)
contains nine alleles in seven genes: ACAD9, GJB2, HFE, MEFV, PIBF1, ACADS and BTD.
The whole genes are conservatively excluded from general fallback; coordinates
from GRCh37 are not assumed to match GRCh38. This versioned list is not a claim
that no additional exceptions have been discovered. An update requires review.

There is **no universal clinical BS1 or PM2 threshold**. The application now
provides configurable **local presets**: BS1 >0.01 FAF95 and PM2 Supporting
<=0.0001 using the upper AF95 bound. These are not disease-calibrated values.
The panel allows saving different thresholds for the exact gene–phenotype and
inheritance context, retaining source and revision history. Disease-specific
clinical interpretation still needs prevalence, penetrance, heterogeneity and
source/callability considerations; no such parameters are inferred by the preset.

A server-managed reviewed registry can supply disease profiles without a VCEP
through `HELPER_ACMG_POPULATION_RULES`. This remains an authoritative full
replacement of the bundled policy; an empty `profiles` list disables all defaults.
To retain bundled VCEP profiles in such a registry, start with the compiled
`vcep_profiles` file and add exact reviewed contexts. The dynamic general BA1
fallback is only enabled when no override is configured.

## Reproducible import

Offline rebuild from downloaded official JSON:

```bash
PYTHONPATH=helper_next/src python scripts/import_acmg_population_vcep.py \
  --summary /path/to/summary.json --documents /path/to/documents \
  --imported-on YYYY-MM-DD
```

Add `--download` to explicitly acquire the summary and linked documents. The
application itself performs no import/network request when loading profiles.
Use `--output /tmp/reviewed-population` to inspect a rebuild before installation.

Changed population fingerprints, non-released documents, invented contexts,
ambiguous profiles and invalid thresholds fail compilation. A failed compile
does not replace the installed artifacts. Catalog and profiles are validated
against a shared digest when loaded; mismatched artifacts fail closed. Imports
should be installed together, without serving requests during replacement.

## Shared engine additions (19 November 2026)

`AF_GLOBAL` compares the source total; `AF_POPMAX` compares eligible raw ancestry
frequencies; `AC` uses an integer threshold (including exact absence at zero).
`AF_LOWER_CI` supports the conservative lower endpoint of a bilateral 99.99%
Clopper–Pearson interval, distinct from FAF95. For LGMD's unspecified-sided 95%
CI, the conservative bilateral upper endpoint is used (quantile 97.5%); MYH7's
source-confirmed one-sided 95% route stays unchanged. Ties select the most
conservative effective comparison, including the raw-AF/CI transition at AC=3.

Alternative routes produce one criterion at the strongest satisfied source
strength. Editing a local threshold removes its source-specific alternative
routes/count shortcuts; the result is labelled LOCAL_OVERRIDE. Count thresholds
are shown as integers in the editor.

Exception/allele-balance reviews use the existing indexed, append-only shared
review store. UNKNOWN/CLEARED/EXCEPTION is distinct from Lynch's founder states.
Source and note are mandatory; reviews are scoped to allele, exact gene/disease/
inheritance and source digest, shared across samples, versioned and revocable.
The server supplies trusted policy/source data and rechecks it on classification
save. No source acquisition or molecular/PVS1 recalculation is added per profile.

Unresolved source contradictions are recorded rather than numerically guessed:
DDX41 PM2, GN023 higher BS1, selected TCF4/CDKL5/SCN/KCNQ1 thresholds and
PDHA1/ETHE1 benign thresholds. Full clinical validation remains outstanding.
