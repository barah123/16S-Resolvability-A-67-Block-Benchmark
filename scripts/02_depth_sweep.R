# =============================================================================
# 02_depth_sweep.R
# Stage 2: for each (block, assay), sweep the TARGET's isolate depth down from
# its full available count, recomputing the collision-based ceiling at each
# tested depth from the SAME cached PCR observations Stage 1 already computed
# (no re-scanning sequences), to find the smallest depth at which the measured
# collision deficit crosses below the frozen, already-declared tolerance
# (0.01; D8/D28) and stays below it at every greater tested depth -- the same
# definition of "required depth" Figure 3/D50 already uses, generalized from
# 4 blocks to the full development tier.
#
# Design decisions, stated rather than assumed (per the project lead's
# confirmed direction: depth-sweep generalizing Figure 3/D50, no habitat-gated
# abstention):
#  - Only the TARGET's depth is swept; neighbours stay at full available
#    depth. This reflects the paper's actual premise -- a target species hard
#    to find many isolates for, checked against a well-referenced neighbour
#    set -- not a symmetric sweep.
#  - "Available depth" = the target's full count of distinct isolate groups
#    in the store, matching reference_depth()'s own definition.
#  - Depths are tested on a fixed grid, not every integer, to keep compute
#    tractable across 31 blocks x 2 assays x many repeats.
#  - 10 random subsamples per tested depth; the MEDIAN deficit is used, to
#    damp single-draw noise without claiming more precision than 10 draws
#    support.
#  - "Required depth" = the smallest tested depth d such that every tested
#    depth >= d has a median deficit < 0.01 (monotonic stable crossing,
#    matching D59's own documented definition: "at the tolerance at its
#    threshold depth, below it at every greater depth"). If no tested depth
#    satisfies this, required depth is NA -- reported as "not yet resolvable
#    within available data", never extrapolated past what was measured.
# =============================================================================

suppressPackageStartupMessages({
  devtools::load_all(here::here("..", "Regioneer", "regioneer"), quiet = TRUE)
  library(data.table)
})

OUT_DIR <- here::here("results")
TOLERANCE <- 0.01   # frozen, project-wide (D8/D28) -- not chosen here
N_REPEATS <- 10
set.seed(20261210)

# NOTE: this script is ABANDONED (see results/STAGE2_ABANDONED.md) and kept only as a record
# of the attempt, per this project's stated discipline of not hiding mistakes. It was written
# before 01_full_depth_resolve.R was refactored to run per-tier with suffixed cache filenames;
# pass the tier name to match (defaults to "development", the tier it was originally run on).
TIER_FOR_SWEEP <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(TIER_FOR_SWEEP) || !nzchar(TIER_FOR_SWEEP)) TIER_FOR_SWEEP <- "development"
cache <- readRDS(file.path(OUT_DIR, sprintf("stage1_cache_%s.rds", TIER_FOR_SWEEP)))
store <- cache$store; panels <- cache$panels; assays <- cache$assays; obs_cache <- cache$obs_cache

store_dt <- data.table::as.data.table(store)
ig_lookup <- unique(store_dt[, .(genome, isolate_group, species)])

depth_grid <- function(max_depth) {
  g <- c(1:10, 12, 15, 20, 25, 30, 40, 50, 65, 80, 100, 125, 150, 200, 250, 300)
  g <- g[g <= max_depth]
  if (!max_depth %in% g) g <- c(g, max_depth)
  sort(unique(g))
}

# Re-wrap a resampled observation subset as a proper <observation> object, re-attaching
# `species` afterward -- observation() keeps only observation_columns() and would otherwise
# drop it, exactly the pattern ispcr() itself uses internally.
make_observation <- function(combo) {
  obs <- observation(combo)
  obs$species <- combo$species
  obs
}

sweep_one <- function(block_id, pnl, assay_obj) {
  obs_full <- data.table::as.data.table(obs_cache[[assay_obj$name]])
  members <- c(pnl$target, pnl$neighbours)
  obs_full <- obs_full[species %in% members]
  obs_full <- merge(obs_full, ig_lookup, by = c("genome", "species"), all.x = TRUE)

  target_groups <- unique(ig_lookup[species == pnl$target]$isolate_group)
  max_depth <- length(target_groups)
  if (max_depth < 2L) return(NULL)

  neighbour_obs <- obs_full[species != pnl$target]
  if (!nrow(neighbour_obs[is.na(failure_code)])) return(NULL)

  grid <- depth_grid(max_depth)
  rows <- lapply(grid, function(d) {
    deficits <- vapply(seq_len(N_REPEATS), function(rep_i) {
      sampled <- sample(target_groups, d)
      tgt_obs <- obs_full[species == pnl$target & isolate_group %in% sampled]
      combo <- rbind(tgt_obs, neighbour_obs, fill = TRUE)
      ok <- combo[is.na(failure_code)]
      if (!nrow(ok) || !any(ok$species == pnl$target) || !any(ok$species != pnl$target)) {
        return(NA_real_)
      }
      ct <- tryCatch(collisions_build(make_observation(combo), pnl, store),
                     error = function(e) NULL)
      if (is.null(ct)) return(NA_real_)
      1 - as.numeric(ceiling_from_collisions(ct, pnl$target))
    }, numeric(1))
    data.table(block_id = block_id, assay = assay_obj$name, depth = d,
               median_deficit = stats::median(deficits, na.rm = TRUE),
               n_valid_draws = sum(!is.na(deficits)))
  })
  out <- rbindlist(rows)
  out[, available_depth := max_depth]
  out
}

cat(sprintf("Sweeping %d blocks x %d assays...\n", length(panels), length(assays)))
all_sweeps <- list()
i <- 0
for (b in names(panels)) {
  for (a in assays) {
    i <- i + 1
    cat(sprintf("[%d/%d] %s / %s\n", i, length(panels) * length(assays), b, a$name))
    r <- tryCatch(sweep_one(b, panels[[b]], a), error = function(e) {
      cat(sprintf("  ERROR: %s\n", conditionMessage(e))); NULL
    })
    if (!is.null(r)) all_sweeps[[length(all_sweeps) + 1]] <- r
  }
}
sweep_dt <- rbindlist(all_sweeps)
fwrite(sweep_dt, file.path(OUT_DIR, "stage2_depth_sweep_raw.csv"))
cat(sprintf("\nSaved %d sweep rows to stage2_depth_sweep_raw.csv\n", nrow(sweep_dt)))

# required depth = smallest grid depth d such that every tested depth >= d has
# median_deficit < TOLERANCE
required <- sweep_dt[, {
  ord <- order(depth)
  d_sorted <- depth[ord]; def_sorted <- median_deficit[ord]
  ok <- def_sorted < TOLERANCE
  ok[is.na(ok)] <- FALSE
  stable_from_end <- rev(cummin(rev(ok)) == 1)
  idx <- which(stable_from_end)
  req <- if (length(idx)) as.double(d_sorted[idx[1]]) else NA_real_
  list(available_depth = available_depth[1], required_depth = req,
       deficit_at_available = def_sorted[length(def_sorted)])
}, by = .(block_id, assay)]

fwrite(required, file.path(OUT_DIR, "stage2_available_vs_required.csv"))
cat("\n=== Available vs required depth ===\n")
required[, resolvable_now := !is.na(required_depth) & available_depth >= required_depth]
print(required[order(block_id, assay)])
cat(sprintf("\n%d of %d (block x assay) cells resolvable at currently available depth\n",
            sum(required$resolvable_now), nrow(required)))
