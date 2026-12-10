# Figure 2: region choice matters, block by block. Deficit at V3-V4 (Herlemann2011) vs. deficit
# at V4 (Caporaso2012), one point per block, for the 62 of 68 blocks where both assays produced
# a usable ceiling. Points below the diagonal: V3-V4 resolves better; above: V4 resolves better.
# The 8 blocks with |difference| > 0.2 (independently verified earlier this session) are labelled.

library(data.table)
library(ggplot2)
withr::with_dir("../../Regioneer", source("manuscript/figures/theme_publication.R"))

TIER_COL <- c(development = PAL$blue, locked_test = PAL$orange, hard_panels = PAL$aqua)
TIER_LAB <- c(development = "Development (31)", locked_test = "Locked-test (22)",
              hard_panels = "Hard panels (15)")

d <- fread("../results/stageA_full_depth_all_tiers.csv")
wide <- dcast(d[!is.na(ceiling)], block_id + tier ~ assay, value.var = "deficit")
setnames(wide, c("V3-V4_Herlemann2011", "V4_515F-806R_Caporaso2012"), c("deficit_v3v4", "deficit_v4"))
wide <- wide[!is.na(deficit_v3v4) & !is.na(deficit_v4)]
wide[, tier_f := factor(tier, levels = names(TIER_COL))]
wide[, sharp_split := abs(deficit_v3v4 - deficit_v4) > 0.2]

cat(sprintf("n=%d blocks with both assays computable, %d sharp splits (>0.2)\n",
            nrow(wide), sum(wide$sharp_split)))

p <- ggplot(wide, aes(x = deficit_v3v4, y = deficit_v4, colour = tier_f)) +
  geom_abline(slope = 1, intercept = 0, colour = PAL$ink_muted, linewidth = 0.5,
              linetype = "22") +
  geom_point(size = 2.4) +
  ggrepel::geom_text_repel(
    data = wide[sharp_split == TRUE], aes(label = block_id), colour = PAL$ink_primary,
    size = PT_ANNOT / .pt, family = FONT_FAMILY, fontface = "italic",
    bg.colour = PAL$surface, bg.r = 0.12, segment.colour = PAL$ink_secondary,
    min.segment.length = 0, box.padding = 0.6, max.overlaps = Inf,
    seed = 20261211, show.legend = FALSE
  ) +
  annotate("text", x = 0.02, y = 0.97, label = "V4 resolves worse ↑", hjust = 0,
           size = PT_ANNOT / .pt, family = FONT_FAMILY, colour = PAL$ink_muted, fontface = "italic") +
  annotate("text", x = 0.6, y = 0.02, label = "V3-V4 resolves worse →", hjust = 0,
           size = PT_ANNOT / .pt, family = FONT_FAMILY, colour = PAL$ink_muted, fontface = "italic") +
  scale_colour_manual(values = TIER_COL, labels = TIER_LAB, name = "Tier") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Deficit at V3-V4 (Herlemann 2011)", y = "Deficit at V4 (Caporaso 2012)") +
  theme_regioneer()

save_pub(p, stem = "fig2_region_comparison", width_in = 6.5, height_in = 6.0, outdir = "out")
cat("Figure 2 (region comparison) done.\n")
