# Legacy VCF header recovery

Some historical indices contain the exact original VCF digest and ANN/CSQ tags
but omit `header_metadata` and `info_definitions`. PVS1 consequently cannot
identify the annotation's Ensembl release, even when the original VCF declares it.

`Priority · ACMG` now recovers these missing resource fields before preparing
evidence. Reindexing an already complete VCF performs the same recovery.
Current indices require no additional source-file read. The original digest,
file size, assembly and annotation tags must match; existing provenance is never
overwritten. Missing originals remain explicitly unresolved. A conflicting or
changed source aborts recovery before any planned updates are committed.

The update preserves release IDs, VCFs, annotations, calls and user worksheets.
Existing ACMG input hashes and work-queue triggers invalidate automatic results
for the affected releases. The regular calculator decides whether PVS1 applies;
the migration never assigns a criterion or strength itself.

For maintenance, preview with:

```bash
PYTHONPATH=helper_next/src python scripts/repair_variant_headers.py \
  --index /path/to/variants.sqlite --report /tmp/header-recovery-preview
```

Add `--apply --recalculate`, using a new report directory, to back up both
databases, commit verified metadata additions, recalculate automatic ACMG and
rebuild default sample tables. This command performs no remote acquisition.
It holds the run's Priority preparation lock and preserves existing user saves.
The JSON report records recovered release IDs and unresolved source files.
