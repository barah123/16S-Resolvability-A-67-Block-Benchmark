# Data provenance

All sequence data in `raw/` is copied verbatim from the gLM project's own already-fetched,
already-QA'd NCBI records — no new sequences were fetched for this project. Copied 10 Dec
2026 from:

```
../gLM/Benchmarking Genomic Embeddings for 16S Discrimination/
  phase2_pilot/raw_species/          -> data/raw/development/      (154 files, 30 blocks)
  phase4_locked_test/raw_species_test/ -> data/raw/locked_test/    (94 files, 22 blocks)
  phase7_extensions/raw_species_hard/  -> data/raw/hard_panels/    (60 files, 15 blocks)
```

These source directories are in gLM's own `.gitignore` (present on disk, not version
controlled there) — copying and checksumming them here is what makes this project's data
durable independent of gLM's working tree.

308 files, 45 MB total, sha256-checksummed in `raw/checksums.json` (one row per file: tier,
filename, hash, byte count) at the moment of copying.

## Deliberately excluded

`phase7_extensions/raw_screen/` and `raw_screen2/` were **not** copied. These are gLM's own
preliminary candidate-screening pools (broader than the final 15 hard-panel blocks —
includes taxa like *Chlamydia*, *Rickettsia*, *Treponema*, *Xylella* that were specifically
screened out because classical methods already solve them at ceiling 1.000) used to select
which candidates became the declared hard panels. They are not part of this project's
67-block target universe; confirmed by comparing block_ids in both sets before excluding.

## Known caveat, carried forward rather than hidden

Every record's `isolate_group` field has `"isolate_inferred": true` — the isolate identity
is parsed from the record's own strain/title fields, not independently verified against
BioSample. Treat it as "best available grouping to prevent counting one genome's sequence
twice," not as confirmed ground truth, consistent with how gLM's own reports describe it.

## Each record's fields (unchanged from source)

`block_id`, `species_query`, `is_target`, `accession`, `organism`, `taxid`, `strain`,
`isolate_group`, `isolate_inferred`, `country`, `isolation_source`, `collection_date`,
`slen`, `title`, `sequence` (full-length, not a pre-sliced V-region).
