# =============================================================================
# 03_combine_tiers.R
# Combines the three tiers' full-depth resolve output into one file, with two
# fixes added after independent statistical review (statistician + verifier
# audit, 10 Dec 2026):
#
#   1. Floating-point clamp: a ceiling computed as exactly 1 in some rows and
#      1 - 1e-16 in others (pure floating-point noise, not a measured
#      difference) produced deficit = 1.11e-16 instead of 0 in at least one
#      row. Deficit is rounded to 6 decimal places before being reported
#      anywhere, so this noise cannot be mistaken for a measured non-zero
#      value.
#
#   2. Reliability flag, not a new threshold: the audit found that of the
#      cells clearing the 0.01 deficit tolerance, a large share do so at a
#      target or neighbour depth below 13 -- the one depth figure this
#      project has independent evidence for (Regioneer's own D49 calibration
#      of the deposits_16s tier, the tier this project's data matches: these
#      are standalone NCBI 16S records, not genome-extracted copies). Nearly
#      all such cells show deficit exactly 0, the signature of "didn't
#      sample enough to find the collision" rather than "no collision
#      exists" -- the same under-sampling mechanism that sank the abandoned
#      Stage 2 depth sweep (results/STAGE2_ABANDONED.md). This is disclosure,
#      not a new verdict: thin_reference_flag marks these cells so a reader
#      can see where the measurement has little power to detect the thing
#      it's being asked to rule out, without inventing or applying any new
#      pass/fail threshold of this project's own choosing.
# =============================================================================

suppressPackageStartupMessages(library(data.table))

OUT_DIR <- here::here("results")
DEPOSITS_MIN_DEPTH <- 13L  # D49's deposits_16s calibration; cited, not chosen here

tiers <- c("development", "locked_test", "hard_panels")
all_rows <- rbindlist(lapply(tiers, function(t) {
  d <- fread(file.path(OUT_DIR, sprintf("stage1_full_depth_resolve_%s.csv", t)))
  d[, tier := t]
  d
}), fill = TRUE)

stopifnot(uniqueN(all_rows$block_id) == 68L, nrow(all_rows) == 136L)

# Fix 1: clamp floating-point noise in deficit
all_rows[, deficit := round(deficit, 6)]

# Fix 2: thin-reference reliability flag (disclosure, not a new verdict)
all_rows[, thin_reference_flag := !is.na(ceiling) &
           (target_depth < DEPOSITS_MIN_DEPTH | neighbour_depth < DEPOSITS_MIN_DEPTH)]

setorder(all_rows, tier, block_id, assay)
out_path <- file.path(OUT_DIR, "stageA_full_depth_all_tiers.csv")
fwrite(all_rows, out_path)

cat(sprintf("Combined %d rows across %d blocks x %d tiers -> %s\n",
            nrow(all_rows), uniqueN(all_rows$block_id), length(tiers), out_path))

flagged <- all_rows[!is.na(ceiling) & deficit < 0.01]
cat(sprintf("Of %d cells clearing the 0.01 tolerance, %d (%.0f%%) are flagged thin_reference\n",
            nrow(flagged), sum(flagged$thin_reference_flag),
            100 * mean(flagged$thin_reference_flag)))
