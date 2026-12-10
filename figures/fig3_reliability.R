# Figure 3: why thin_reference_flag exists. Deficit vs. the thinner side's reference depth
# (log scale), both assays, all 68 blocks. Reference lines at the 0.01 deficit tolerance
# (horizontal) and depth 13 (vertical, D49's deposits_16s calibration -- the one depth figure
# this project has independent evidence for). The cluster of deficit~0 points to the LEFT of
# the depth-13 line is the "didn't sample enough to find the collision" signature the
# statistician audit flagged (23 of 49 tolerance-clearing cells, 47%).

library(data.table)
library(ggplot2)
withr::with_dir("../../Regioneer", source("manuscript/figures/theme_publication.R"))

TIER_COL <- c(development = PAL$blue, locked_test = PAL$orange, hard_panels = PAL$aqua)
TIER_LAB <- c(development = "Development (31)", locked_test = "Locked-test (22)",
              hard_panels = "Hard panels (15)")

d <- fread("../results/stageA_full_depth_all_tiers.csv")
d <- d[!is.na(ceiling)]
d[, tier_f := factor(tier, levels = names(TIER_COL))]
d[, min_side_depth := pmin(target_depth, neighbour_depth)]
d[, deficit_plot := pmax(deficit, 2e-4)]   # a floor for display only, so deficit=0 is visible on a log y-axis

p <- ggplot(d, aes(x = min_side_depth, y = deficit_plot, colour = tier_f)) +
  annotate("rect", xmin = 0.5, xmax = 13, ymin = 2e-4, ymax = 0.01,
           fill = PAL$neutral_fill, alpha = 0.5, colour = NA) +
  geom_hline(yintercept = 0.01, colour = PAL$ink_secondary, linewidth = 0.5, linetype = "22") +
  geom_vline(xintercept = 13, colour = PAL$ink_secondary, linewidth = 0.5, linetype = "22") +
  geom_point(aes(shape = thin_reference_flag), size = 2.2, alpha = 0.85) +
  annotate("text", x = 1.1, y = 0.012, label = "0.01 tolerance", hjust = 0, vjust = 0,
           size = PT_ANNOT / .pt, family = FONT_FAMILY, colour = PAL$ink_secondary) +
  annotate("text", x = 14, y = 0.8, label = "depth = 13\n(D49)", hjust = 0,
           size = PT_ANNOT / .pt, family = FONT_FAMILY, colour = PAL$ink_secondary, lineheight = 0.9) +
  annotate("text", x = 0.6, y = 3e-4, label = "thin + apparently resolved", hjust = 0,
           size = PT_ANNOT / .pt, family = FONT_FAMILY, colour = PAL$ink_muted, fontface = "italic") +
  scale_x_log10(breaks = c(1, 2, 5, 13, 30, 100, 300)) +
  scale_y_log10(breaks = c(2e-4, 0.001, 0.01, 0.1, 0.5),
                labels = c("0", "0.001", "0.01", "0.1", "0.5")) +
  scale_colour_manual(values = TIER_COL, labels = TIER_LAB, name = "Tier") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1),
                     labels = c(`FALSE` = "Reliably referenced",
                                `TRUE` = "Thin reference (<13 at one side)"),
                     name = NULL) +
  labs(x = "Thinner side's reference depth (isolate groups, log scale)",
       y = "Deficit (1 − ceiling, log scale)") +
  theme_regioneer() +
  theme(legend.box = "vertical")

save_pub(p, stem = "fig3_reliability", width_in = 7.0, height_in = 6.0, outdir = "out")
cat("Figure 3 (reliability disclosure) done.\n")
