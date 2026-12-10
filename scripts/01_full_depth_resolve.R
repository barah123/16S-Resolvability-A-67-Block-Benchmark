# =============================================================================
# 01_full_depth_resolve.R
# Stage 1 of this project's pipeline: build a Regioneer reference_store and one
# panel per development-tier block from gLM's already-archived raw NCBI
# records, then run Regioneer's unmodified resolve() engine at FULL available
# depth for both primer pairs the manuscript already uses. No depth sweep yet
# (that is Stage 2) and no abstain()/refusal_rule verdict (per the project
# lead's decision: the 5-habitat depth gate does not cover these taxa, so this
# project reports ceiling + available-vs-required depth instead, the same
# quantity Figure 3/D50 already reports).
#
# Field mapping from gLM's raw records to reference_store's required columns
# (regioneer/R/references.R reference_columns()), each decision stated rather
# than assumed:
#   species           <- species_query
#   isolate_group      <- isolate_group               (already in the source)
#   genome             <- accession                   (one accession = one copy here)
#   seq                <- sequence
#   coords             <- "1-{slen}"                  (already-extracted full extent)
#   strand             <- "+"                         (as-deposited; ispcr() itself
#                          searches both strands regardless via strand_policy="both",
#                          so this is metadata, not a computational input)
#   copy_id            <- accession                   (one copy per accession here)
#   provenance_tier    <- "B"                         (implementation plan Stage 2.3:
#                          Tier A = complete genomes; Tier B = curated full-length 16S
#                          references, not assemblies -- these are standalone NCBI "16S
#                          ribosomal RNA gene" records, matching B exactly)
#   source             <- "NCBI (via gLM archive)"
#   retrieval_date     <- "2026-12-10"                (date THIS project archived the
#                          data; not necessarily gLM's original NCBI fetch date)
#   sequence_checksum  <- sha256(seq), computed here
#   taxonomy_version   <- "ncbi-taxid-as-declared"     (CAVEAT: this project's store
#                          uses each record's own NCBI organism/taxid as declared, not
#                          independently reconciled through Regioneer's own taxonomy
#                          crosswalk machinery -- stated here, not hidden)
# =============================================================================

suppressPackageStartupMessages({
  devtools::load_all(here::here("..", "Regioneer", "regioneer"), quiet = TRUE)
  library(jsonlite); library(data.table); library(digest)
})

# Tier name passed as the first CLI arg: development | locked_test | hard_panels.
# Each tier's raw data and outputs are kept separate; combined later by 03_combine_tiers.R.
TIER <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(TIER) || !nzchar(TIER)) TIER <- "development"
stopifnot(TIER %in% c("development", "locked_test", "hard_panels"))

RAW_DIR <- here::here("data", "raw", TIER)
OUT_DIR <- here::here("results")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

files <- list.files(RAW_DIR, pattern = "\\.json$", full.names = TRUE)
cat(sprintf("Reading %d raw species files from %s tier...\n", length(files), TIER))

g <- function(x, default = NA) if (is.null(x)) default else x

records <- rbindlist(lapply(files, function(f) {
  recs <- fromJSON(f, simplifyVector = FALSE)
  rbindlist(lapply(recs, function(r) {
    data.table(
      block_id = g(r$block_id, NA_character_), species = g(r$species_query, NA_character_),
      is_target = g(r$is_target, NA), accession = g(r$accession, NA_character_),
      isolate_group = g(r$isolate_group, NA_character_),
      taxid = g(r$taxid, NA_integer_), slen = g(r$slen, NA_integer_),
      seq = toupper(g(r$sequence, NA_character_))
    )
  }), fill = TRUE)
}), fill = TRUE)

cat(sprintf("%d sequence records across %d blocks, %d species\n",
            nrow(records), uniqueN(records$block_id), uniqueN(records$species)))

# ---- build the reference_store ---------------------------------------------
copies <- records[, .(
  species, isolate_group, genome = accession, seq, coords = paste0("1-", slen),
  strand = "+", copy_id = accession, provenance_tier = "B",
  source = "NCBI (via gLM archive)", retrieval_date = "2026-12-10",
  sequence_checksum = vapply(seq, digest, character(1), algo = "sha256"),
  taxonomy_version = "ncbi-taxid-as-declared"
)]

store <- reference_store(copies)
validate_reference_store(store)
print(store)

# ---- build one panel per block (target = is_target==TRUE species) ----------
block_ids <- unique(records$block_id)
panels <- lapply(block_ids, function(b) {
  sub <- records[block_id == b]
  tgt <- unique(sub[is_target == TRUE]$species)
  nbr <- setdiff(unique(sub$species), tgt)
  if (length(tgt) != 1L) {
    cat(sprintf("  SKIP %s: %d target species (expected exactly 1)\n", b, length(tgt)))
    return(NULL)
  }
  if (!length(nbr)) {
    cat(sprintf("  SKIP %s: no neighbour species\n", b))
    return(NULL)
  }
  panel(target = tgt, neighbours = nbr, habitat = NA_character_,
        neighbour_source = "declared")
})
names(panels) <- block_ids
panels <- panels[!vapply(panels, is.null, logical(1))]
cat(sprintf("\n%d panels built (one per block, excluding any skipped)\n", length(panels)))

# ---- the two primer pairs the manuscript already uses -----------------------
assays <- assays_from_tables()
assays <- assays[vapply(assays, function(a) a$name, character(1)) %in%
                   c("V3-V4_Herlemann2011", "V4_515F-806R_Caporaso2012")]
cat(sprintf("Assays: %s\n", paste(vapply(assays, function(a) a$name, character(1)), collapse = ", ")))

# ---- pre-compute ispcr once per assay over the whole store (memoisation) ----
cat("\nRunning in-silico PCR once per assay over the full store...\n")
obs_cache <- ispcr_cache(store, assays)
for (a in names(obs_cache)) {
  print(ispcr_summary(obs_cache[[a]]))
}

# ---- resolve every panel against both assays, full available depth ---------
cat("\nResolving all panels at full available depth...\n")
res_list <- lapply(names(panels), function(b) {
  r <- tryCatch(resolve(panels[[b]], assays, store, observations = obs_cache),
                error = function(e) {
                  cat(sprintf("  ERROR resolving %s: %s\n", b, conditionMessage(e)))
                  NULL
                })
  if (is.null(r)) return(NULL)
  r$block_id <- b
  r
})
res_list <- res_list[!vapply(res_list, is.null, logical(1))]
full_depth <- rbindlist(lapply(res_list, as.data.frame), fill = TRUE)
full_depth[, deficit := 1 - ceiling]
setorder(full_depth, block_id, assay)

out_path <- file.path(OUT_DIR, sprintf("stage1_full_depth_resolve_%s.csv", TIER))
fwrite(full_depth, out_path)
cat(sprintf("\nSaved %d (block x assay) rows to %s\n", nrow(full_depth), out_path))

# Cache the expensive objects (store, panels, assays, the PCR scan itself) in case a later
# analysis wants them without re-scanning every sequence again.
cache_path <- file.path(OUT_DIR, sprintf("stage1_cache_%s.rds", TIER))
saveRDS(list(store = store, panels = panels, assays = assays, obs_cache = obs_cache),
        cache_path)
cat(sprintf("Cached store/panels/assays/obs_cache to %s\n", cache_path))

cat("\n=== Summary ===\n")
print(full_depth[, .(block_id, assay, target_depth, neighbour_depth, ceiling, deficit,
                     n_failed, n_observations)])
