# ACMG storage and consultation before expanding the criteria

## Implemented

- Public population profiles and full gnomAD evidence snapshots are shared across
  runs in `acmg_evidence.sqlite3`, next to the configured gnomAD frequency cache.
  `HELPER_ACMG_EVIDENCE_DB` can select another archive. It must be distinct from
  run interpretation databases.
- Each object is canonical JSON identified by SHA256 of its type and contents,
  compressed with zlib, and immutable: normal SQL UPDATE/DELETE are blocked.
  Different release/content creates another object. No existing object is replaced.
- The shared source contains the public allele, release, source URL and complete
  evidence. Patient/sample identifiers, transcript selections and worksheet notes
  remain in each run. A profile or source snapshot is not copied per revision.
- Run revisions retain outcome, identity, applied criteria, evidence digest and
  public references. Legacy inline assessments remain readable. Full reads restore
  the original JSON assessment, with object-size/hash verification.
- Classification heads contain compact identity and applied criteria. Variant
  table reads use the existing `classification_variant` index without joining
  large revision payloads or expanding source objects. Legacy heads use a read-only
  fallback until migrated.
- The web worksheet opts into compact load/save responses. The frequency panel
  receives only its displayed Joint facts; it does not transfer hundreds of
  population rows. Complete server-side evidence still determines the same token.
- Profile JSON is validated/indexed once per file revision, then looked up by
  exact gene/disease/inheritance. File replacement or content change invalidates
  the cache. Concurrent cold readers share one load. Returned values are copies.
- Shared-object reads use a cache capped at 16 MiB of JSON and 1,024 objects, indexed cold batches and
  explicit read-only connections. Missing references mark compact worksheets for
  review; full audit reads reject missing/corrupted objects instead of fabricating data.

Clinical scoring, thresholds, population selection and ACMG evidence strengths
are unchanged by these storage optimizations. PVS1 molecular computation remains
separate. This does not yet deduplicate every existing PVS1/automatic cache payload.

## Measured offline scenario

Reproduce from the repository root:

```bash
PYTHONPATH=helper_next/src python scripts/benchmark_acmg_storage.py
```

The benchmark uses one recorded gnomAD fixture replicated over **200 synthetic
contexts**, **40 distinct synthetic alleles**, and **3 revisions per context**.
It compares the previous inline schema to the new layout, verifies the same
clinical summaries and expanded assessment, and includes the shared database
and SQLite WAL/SHM files in the optimized disk total. It uses no network or real
run and does not represent clinical validation or a production latency guarantee.

Observed in this workspace:

| Measurement | Previous layout | Optimized layout |
| --- | ---: | ---: |
| Total disk space, 600 revisions | 27,488,256 bytes | 2,920,448 bytes |
| Median query for 50 heads | 5.296 ms | 0.886 ms |
| JSON detail response | 51,593 bytes | 2,379 bytes, compact |
| Lookup in a 200-profile registry | 5.425 ms, reparse/validate each time | 0.038 ms, warm indexed cache |

This scenario saves **89.38%** of disk space, makes the head query about **6x**
faster, and reduces the detail transfer by about **95%**. It stores 41 public
objects: 40 source snapshots and one shared profile. Results vary with distinct
alleles, profile size, repeated samples, revision counts, hardware and cache state.

These measurements cover local storage/query/serialization; they do not measure
end-to-end network latency, reference acquisition or molecular analysis.

## Existing archives

New saves use the optimized layout. Old archives are not rewritten merely by
opening a worksheet. Use a deliberate migration with a SQLite backup:

```bash
PYTHONPATH=helper_next/src python scripts/optimize_acmg_storage.py \
  --run-dir /path/to/run \
  --backup /path/to/backups/interpretations-before-sharing.sqlite \
  --compact
```

The migration is bounded and restartable. It preserves identity, revision numbers,
dates, notes, logical assessments and original content hashes, while replacing
inline public data with durable references. Shared objects commit before any
reference. Interrupted migrations can leave harmless unreferenced public objects;
they do not leave committed references to uncommitted data. It processes a bounded
initial revision set and updates only matching current heads, preserving concurrent
saves. Each batch is atomic.

`--compact` performs VACUUM after migration to reclaim free pages; run it during
maintenance because SQLite needs a write lock and temporary disk space. Without
VACUUM, freed pages can be reused but the database file may not shrink immediately.
Backup files intentionally retain their original size until separately archived.

## Backup and portability

The shared evidence archive is **durable audit data**, not a disposable cache.
Back up it and the run databases together using SQLite backup or a consistent
snapshot, including WAL state. Do not copy only the main file of a live WAL database.
Do not delete old objects just because the current profile or gnomAD release changed.

To transfer a run, export only its referenced public objects:

```bash
PYTHONPATH=helper_next/src python scripts/optimize_acmg_storage.py \
  --run-dir /path/to/run --export-evidence /path/to/transfer/evidence.sqlite3
```

Transfer that companion together with `interpretations.sqlite`. On the destination,
merge the companion into the shared archive (verified, duplicate inserts ignored):

```bash
PYTHONPATH=helper_next/src python scripts/optimize_acmg_storage.py \
  --run-dir /path/to/transferred/run --restore-evidence /path/to/transfer/evidence.sqlite3
```

Alternatively `HELPER_ACMG_EVIDENCE_DB` can point to a standalone companion.
Both modes retain the complete original source/profile data for reconstruction.

## Before broader ACMG rollout

See the [100-genome scalability assessment](ACMG_SCALABILITY_100_GENOMES.md):
compact heads remain fast at one million synthetic rows, but whole-genome
preparation, remote frequency acquisition and first-load priority computation
still require changes before mass processing.

- Keep public references immutable and private clinical revisions scoped to runs.
- Reuse the compact-head read path for additional criteria; avoid copying new
  source datasets into every row or resolving full evidence for a variant table.
- Extend the explicit public-object kinds as new source adapters are introduced.
- Benchmark representative real run copies, including cold reads and concurrent
  workers, before sizing mass evaluation or promising end-to-end response times.
- Validate rule-specific behavior separately from storage/performance validation.
