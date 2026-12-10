# Figure 1: cross-method validation. Regioneer's exact-match collision ceiling vs. gLM's
# independently-computed theoretical ceiling, both at V4, for the 65 of 68 blocks where both
# are computable. Confirmed (04_cross_method_comparison.R's header) that the two formulas are
# the same mathematical construction (sum of per-sequence max-class-weight over total weight),
# computed by two independently-built codebases -- this is the paper's cross-validation result.
#
# Colour: reuses Regioneer's own already-validated 3-slot categorical palette verbatim
# (PAL$blue/orange/aqua from manuscript/figures/palette.R; validated earlier this session,
# ALL CHECKS PASS including CVD separation) for the tier variable, so the two sibling
# projects share one visual identity rather than inventing a second one.
#
# Theme/export: reuses Regioneer's theme_publication.R infrastructure (PLOS Comp Biol canvas/
# type/export) as a working default -- this project has no declared target venue yet, so this
# is a reasonable, stated assumption, not a silent one.

library(data.table)
library(ggplot2)
# theme_publication.R sources palette.R with a path relative to Regioneer's own project root
# (how its own figure scripts are normally run), so the working directory is switched there
# just for this one sourcing call, then restored.
withr::with_dir("../../Regioneer", source("manuscript/figures/theme_publication.R"))

TIER_COL <- c(development = PAL$blue, locked_test = PAL$orange, hard_panels = PAL$aqua)
TIER_LAB <- c(development = "Development (31)", locked_test = "Locked-test (22)",
              hard_panels = "Hard panels (15)")

d <- fread("../results/stageB_cross_method_comparison.csv")
d <- d[!is.na(ceiling) & !is.na(glm_v4_ceiling)]
d[, tier_f := factor(tier, levels = names(TIER_COL))]
d[, outlier := abs(ceiling_diff) > 0.1]

p <- ggplot(d, aes(x = glm_v4_ceiling, y = ceiling, colour = tier_f)) +
  geom_abline(slope = 1, intercept = 0, colour = PAL$ink_muted, linewidth = 0.5,
              linetype = "22") +
  geom_point(aes(shape = thin_reference_flag), size = 2.4, stroke = 1) +
  ggrepel::geom_text_repel(
    data = d[outlier == TRUE], aes(label = block_id), colour = PAL$ink_primary,
    size = PT_ANNOT / .pt, family = FONT_FAMILY, fontface = "italic",
    bg.colour = PAL$surface, bg.r = 0.12, segment.colour = PAL$ink_secondary,
    min.segment.length = 0, box.padding = 0.6, max.overlaps = Inf,
    seed = 20261211, show.legend = FALSE
  ) +
  scale_colour_manual(values = TIER_COL, labels = TIER_LAB, name = "Tier") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1),
                     labels = c(`FALSE` = "Reliably referenced",
                                `TRUE` = "Thin reference (<13 at one side)"),
                     name = NULL) +
  coord_equal(xlim = c(0.4, 1.02), ylim = c(0.4, 1.02)) +
  labs(x = "gLM ceiling (independent codebase)", y = "Regioneer ceiling (this project's engine)") +
  theme_regioneer() +
  theme(legend.box = "vertical")

save_pub(p, stem = "fig1_cross_method_ceiling", width_in = 6.5, height_in = 6.0, outdir = "out")
cat("Figure 1 (cross-method ceiling agreement) done.\n")
cat(sprintf("n=%d points, %d outliers labelled\n", nrow(d), sum(d$outlier)))
