# Population source fixtures

`cspec_20261119.json.gz` contains the official CSpec summary and all 127 linked
JSON documents, acquired/rechecked on 18–19 November 2026. The full 130-ruleset
population catalog is reproducible from this archive without network access.
Source: https://cspec.genome.network/cspec/CriteriaCode/summary; each document's
original URL, version and DOI remain in the catalog and raw response.

`published_cspec/` contains published HTML and version histories for GN024,
GN036, GN081, GN084, GN090 and GN112. Their current JSON records are reopened;
tests independently check published date, DOI, gene/disease/inheritance context,
population text and instructions, and match the saved publication proof.
`lynch_cspec/` contains the separately verified four published Lynch sources.

Gzip uses a fixed timestamp for reproducibility. Source fixtures are public
ClinGen specifications; allele counts in unit tests are synthetic. They do not
constitute independent clinical validation. MYH7 real-variant references and
their limitations are described in `docs/ACMG_POPULATION_MYH7_REFERENCE.md`.

`non_cancer/` contains two live public BRCA1 site captures acquired on
2026-11-20 through the dedicated historical adapter: `17-43124028-C-T` is
observed separately in v2.1.1 exomes (2/236530) and v3.1.2 genomes (1/147914);
`17-43124028-C-G` has no record in either cohort and includes two independent
regional coverage summaries. NCBI projected alleles, cohort IDs, original null
counts and query/coverage digests remain in each capture. Coverage is from the
parent total cohort, not measured directly in the non-cancer subset. Any cleared
review in tests is synthetic. See `docs/ACMG_POPULATION_NON_CANCER.md`; these
captures test acquisition and guards, not clinical classifications.
