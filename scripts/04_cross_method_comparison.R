# =============================================================================
# 04_cross_method_comparison.R
# Pulls gLM's own already-computed classical scores for these same 68 blocks
# and compares them against this project's Regioneer-engine numbers, at the
# one region both sides score directly: V4.
#
# gLM citation (verified directly against the live Zenodo record, not the
# repository's own draft .zenodo.json, which lists a different, stale author
# set -- confirmed 10 Dec 2026 by fetching the DOI):
#   Appiah PY, Ortega-Santos CP, Perez-Losada M. Readout choice, not model
#   choice, determines whether pretrained genomic language models help: a
#   pre-registered benchmark on fine-scale 16S rRNA discrimination. Zenodo;
#   2026. doi:10.5281/zenodo.24086465
# Data read from commit 3e9783f (branch review-response-sequence-disjoint) of
# github.com/barah123/Readout-Choice-in-16S-Genomic-Model-Evaluation.
# Verified 10 Dec 2026: the DOI above archives tag v1.0.0 (commit 0dcc4e9),
# an ancestor of 3e9783f; `git log v1.0.0..3e9783f -- <these 3 files>` is
# empty, i.e. these three score files are byte-identical between the two
# commits -- the exact numbers used below are the ones archived under the
# DOI, not a later, un-archived revision.
#
# Why V4 only, not V3-V4: gLM scores single discrete regions (V1..V9); it has
# no combined V3+V4 span matching Regioneer's V3-V4_Herlemann2011 assay. V3
# alone is frequently ineligible/NaN in gLM's own data, so no reliable
# approximation exists. Documented here rather than forcing a mismatched
# comparison; V3-V4_Herlemann2011 rows are carried through with the
# comparison columns left NA.
#
# Two different gLM quantities are pulled, kept distinct -- they answer
# different questions:
#   - glm_v4_ceiling: gLM's own "A_ceiling" (protocol section 8:
#     A_ceiling = sum_s max_y w(s,y) / sum_s sum_y w(s,y)), a theoretical
#     upper bound on classification accuracy from shared/ambiguous sequences.
#     Confirmed by reading both formulas directly: this is the SAME
#     mathematical construction as Regioneer's own ceiling_from_collisions()
#     (sum of per-haplotype max-class-weight, over total weight) -- two
#     independently-built codebases computing the same theoretical quantity.
#     This is the apples-to-apples comparison.
#   - glm_v4_kmer_accuracy: gLM's C_kmer, a REALIZED trained classifier's
#     cross-validated accuracy (k-mer features + RF/linear probe), not a
#     bound. Only pulled from the development tier, where gLM's own output
#     is keyed per-region (block|V4) so C_kmer is reliably AT V4. The
#     locked-test/hard-panels tiers report C_kmer as a single block-level
#     number evaluated at whichever region had the most cross-validation
#     support per fold (gLM's own "_chosen_regions", which varies and is
#     frequently NOT V4) -- using that number as if it were V4-specific
#     would be comparing different regions under the same column name, so it
#     is deliberately left NA for those two tiers rather than approximated.
#
# A real, stated difference in class structure, not hidden: Regioneer's
# ceiling is a 2-class (target vs. pooled neighbours, species-balanced 50/50)
# quantity; gLM's A_ceiling is computed over however many species the block
# actually declares (multi-class, weighted per gLM's own protocol section 8,
# not necessarily 50/50 pooled). Both measure "how separable is the target
# from its declared neighbours," but via different class-structuring
# conventions -- a real methodological difference worth stating in any
# write-up, not a flaw in either method.
# =============================================================================

suppressPackageStartupMessages(library(data.table))
library(jsonlite)

GLM_DIR <- here::here("..", "gLM", "Benchmarking Genomic Embeddings for 16S Discrimination")
OUT_DIR <- here::here("results")

# gLM's JSON was written by Python with its non-standard bare `NaN` literal, which jsonlite
# correctly refuses to parse (not valid JSON). Substituted for `null` before parsing -- the
# values this project reads (_ceiling_bal, C_kmer) use NaN to mean "not computable here",
# identical in meaning to NA, so this is a safe, meaning-preserving substitution, not a
# silent change to any value this script actually uses.
read_json_tolerant <- function(path) {
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  txt <- gsub("\\bNaN\\b", "null", txt)
  fromJSON(txt, simplifyVector = FALSE)
}

# ---- development tier: keyed "{block}|{region}", per-region C_kmer -----------
dev <- read_json_tolerant(file.path(GLM_DIR, "phase2_pilot", "readout_results_full.json"))
num_or_na <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
dev_v4 <- rbindlist(lapply(names(dev), function(k) {
  parts <- strsplit(k, "\\|")[[1]]
  if (length(parts) != 2L || parts[2] != "V4") return(NULL)
  r <- dev[[k]]
  data.table(block_id = parts[1], glm_v4_ceiling = num_or_na(r[["_ceiling_bal"]]),
             glm_v4_kmer_accuracy = num_or_na(r[["C_kmer"]]))
}))

# ---- locked-test and hard-panels tiers: keyed by block only, _ceilings$V4 ----
read_ceiling_only <- function(path) {
  d <- read_json_tolerant(path)
  rbindlist(lapply(names(d), function(b) {
    r <- d[[b]]
    v4 <- r[["_ceilings"]][["V4"]]
    data.table(block_id = b, glm_v4_ceiling = num_or_na(v4),
               glm_v4_kmer_accuracy = NA_real_)
  }))
}
locked <- read_ceiling_only(file.path(GLM_DIR, "phase4_locked_test", "locked_test_scores.json"))
hard <- read_ceiling_only(file.path(GLM_DIR, "phase7_extensions", "hard_scores.json"))

glm_scores <- rbindlist(list(dev_v4, locked, hard))
cat(sprintf("Pulled gLM V4 scores for %d blocks (%d with dev-tier per-region C_kmer)\n",
            nrow(glm_scores), sum(!is.na(glm_scores$glm_v4_kmer_accuracy))))

# ---- merge onto this project's own V4 rows ------------------------------------
ours <- fread(file.path(OUT_DIR, "stageA_full_depth_all_tiers.csv"))
ours_v4 <- ours[assay == "V4_515F-806R_Caporaso2012"]

merged <- merge(ours_v4, glm_scores, by = "block_id", all.x = TRUE)
merged[, ceiling_diff := ceiling - glm_v4_ceiling]   # positive: Regioneer sees MORE separability

out_path <- file.path(OUT_DIR, "stageB_cross_method_comparison.csv")
fwrite(merged, out_path)
cat(sprintf("Saved %d rows to %s\n", nrow(merged), out_path))

valid <- merged[!is.na(ceiling) & !is.na(glm_v4_ceiling)]
cat(sprintf("\n%d blocks with both ceilings computable at V4\n", nrow(valid)))
cat(sprintf("Mean |ceiling_diff| = %.4f; median = %.4f\n",
            mean(abs(valid$ceiling_diff)), median(abs(valid$ceiling_diff))))
cat(sprintf("Blocks with |ceiling_diff| > 0.1 (the two methods meaningfully disagree): %d\n",
            sum(abs(valid$ceiling_diff) > 0.1)))

cat("\n=== Largest disagreements ===\n")
print(valid[order(-abs(ceiling_diff)), .(block_id, tier, ceiling, glm_v4_ceiling, ceiling_diff,
                                        thin_reference_flag)][1:15])
