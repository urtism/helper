# APC and BRCA historical non-cancer data

Implemented on 2026-11-20 for population criteria only. The three CSpec documents
GN089 v2.1, GN092 v1.2 and GN097 v1.2 were downloaded again; their population
digests match the installed catalog. Sources:
[APC](https://cspec.genome.network/cspec/ui/svi/doc/GN089?version=2.1),
[BRCA1](https://cspec.genome.network/cspec/ui/svi/doc/GN092?version=1.2),
[BRCA2](https://cspec.genome.network/cspec/ui/svi/doc/GN097?version=1.2).

APC uses the non-cancer v2.1.1 exomes. BRCA evaluates those exomes and the
non-cancer v3.1.2 genomes independently. The latter is the actual v3.1 patch
served by the browser; it is not relabelled as v3.1 or v4. See the
[official v3.1.2 release explanation](https://gnomad.broadinstitute.org/news/2021-10-gnomad-v3-1-2-minor-release/).
The v2 API's genome component is the total cohort even when non-cancer is
selected. The adapter requests only its exome component, as confirmed by the
[official v2 query implementation](https://github.com/broadinstitute/gnomad-browser/blob/main/graphql-api/src/queries/variant-datasets/gnomad-v2-variant-queries.ts).

`helper_variants.gnomad_non_cancer` stores a separate indexed
`non_cancer_frequencies` table in the existing public frequency database. Keys
include adapter version, original allele, historical cohort and release. Reads
do not fetch, project or create a database. Explicit acquisition uses two
bounded workers and shared in-flight requests; completed immutable source data
is reused across genes and runs. Errors and failed coverage queries retry after
the existing backoff. This does not invalidate the molecular/PVS1 cache.

When assemblies differ, acquisition uses NCBI contextual-allele projection.
Source and target build, chromosome, position, REF and ALT are checked when the
cache is read and when evidence is evaluated. An ambiguous or failed projection
cannot silently become absence. The original identity and projected source
alleles remain in the evidence. Joint v4 and non-UKB data are never substituted.

BA1/BS1 evaluate each cohort with its own AF, AN, FAF, quality and coverage.
BRCA chooses the strongest satisfied source strength, counting each code once.
Source exception/founder review is still required. Missing historical FAF can
use the guarded Poisson reconstruction: the five eligible continental groups
are AFR, AMR, EAS, NFE and SAS; the v3 MID exclusion is preserved. Overlapping
sex/subpopulation rows remain in audit but are excluded from ancestry sums.
Original missing FAF values are not overwritten. The source method is
[gnomAD's frequency-generation code](https://github.com/broadinstitute/gnomad_qc/blob/main/gnomad_qc/v2/annotations/generate_frequency_data.py);
its SHA-256 and that of the population policy are retained with calculations.

APC PM2 uses total non-cancer exome AF. For AC greater than one, the comparison
is **<=0.000003**, including equality as specified in GN089; for AC at most one,
it remains **<0.00001**. A missing allele cannot provide this denominator:
unobserved APC alleles remain non-evaluable without independent callability/AN.

BRCA PM2 is a source-specific paired absence route for SNVs. Both exact product
lookups must complete, both must report no observed record, and both independent
51-base regional queries must return complete coverage with average depth >=25.
HELPER additionally requires every base to satisfy its existing adequacy check
(mean >=20 and fraction covered at 20x >=0.8). One observation in either cohort,
a failed query, wrong allele/build, missing coverage or an indel prevents PM2.
AC and AN remain null for missing records; no frequency or denominator is
manufactured. These checks are separate from generic frequency-based AC=0.

The API coverage is measured in the **parent total cohort**, not directly in the
non-cancer subset. It is labelled accordingly in audit and the worksheet. Even
after the numerical conditions pass, PM2 remains non-evaluable until a user
records a source-linked review confirming its applicability under Appendix G.
That review is shared only by exact allele, gene, phenotype, inheritance and
specification revision, and can be revoked. An EXCEPTION review excludes the
criterion. The paired-absence coverage contract is part of the review key:
older benign-only BRCA reviews cannot clear this new condition. The PM2 absence threshold stays zero; the BS1 threshold remains
editable without discarding source guards.

The worksheet shows both independent counts/releases and their outcomes. Compact
responses retain both coverage summaries; full saved evidence also retains
projection, query and coverage digests, source cohort IDs and original nulls.
Public historical provenance is archived once with the shared source object,
instead of being duplicated in every sample/run classification snapshot.

## Verification

Offline tests cover cohort isolation, exact threshold boundaries, observed APC
rarity, paired BRCA absence, missing/erroneous data, coverage, projection,
review gating, provenance, concurrent request sharing and compact API output.

Two live public-site captures on 2026-11-20 are in
`tests/fixtures/acmg_population/non_cancer/`:

- GRCh38 `17-43124028-C-T` maps to GRCh37 `17-41276045-C-T`. The separate
  non-cancer counts are 2/236530 (v2 exome) and 1/147914 (v3 genome), so PM2 is
  not met.
- GRCh38 `17-43124028-C-G` has no record in either historical cohort. Both
  independent regional coverage queries pass; transfer still requires review
  of parent-cohort coverage applicability. Test reviews are synthetic and do
  not constitute a clinical interpretation of this allele.

These are acquisition/implementation checks, not clinical validation of the
whole VCEP or independent expert classifications for every profile.
