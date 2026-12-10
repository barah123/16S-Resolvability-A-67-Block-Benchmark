# 16S-Resolvability-A-67-Block-Benchmark — project brief

A new, separate paper. Reuses two existing things as tools rather than rebuilding either:
Regioneer's classical resolvability engine (in-silico PCR + exact-sequence collision +
calibrated required-depth + three-state refuse logic), and gLM's already-fetched,
already-QA'd taxon block data. No genomic language model involved — this is a classical,
non-ML paper, which sidesteps everything gLM's own benchmark found troubling about that
mechanism.

**gLM citation** (verified against the live Zenodo record 10 Dec 2026, not the repository's
own draft `.zenodo.json`, which lists a different, stale author set):

> Appiah PY, Ortega-Santos CP, Perez-Losada M. Readout choice, not model choice, determines
> whether pretrained genomic language models help: a pre-registered benchmark on fine-scale
> 16S rRNA discrimination. Zenodo; 2026. doi:10.5281/zenodo.24086465

No separate peer-reviewed or preprint citation exists yet for gLM as of this writing --
cite only the Zenodo archive above, and update this entry if/when a manuscript is posted or
published. The specific score files this project reads from (see
`scripts/04_cross_method_comparison.R`'s header) were verified byte-identical to the v1.0.0
tag the DOI archives, even though read from a later commit.

## Research question

For a large, pre-existing set of taxon groups that the literature has specifically claimed
16S rRNA "cannot resolve" (or can, depending on the source), what does Regioneer's own
calibrated, refuse-when-thin method say — and at what reference depth does each claim
actually hold or fail?

This generalizes something Regioneer's own manuscript already does narrowly: its Figure 3
("required reference depth varies 25-fold across four example taxon groups") already uses
four blocks lifted from gLM's locked-test set (`brucella_ochrobactrum`,
`proteus_morganellaceae`, `streptomyces`, `rhizobium_agrobacterium`) as illustrative
examples. This paper runs the same logic across gLM's **entire** taxon universe, not four
cherry-picked blocks.

## Why this needs no new primary data collection

gLM already fetched, QA'd, and archived full-length 16S records (not V-region slices) with
isolate/strain identity attached, for ~67 taxon blocks across three tiers. Confirmed directly
by reading one record (`phase4_locked_test/raw_species_test/brucella_ochrobactrum__Brucella_melitensis.json`):
each entry carries `block_id`, `species_query`, `accession`, `strain`, `isolate_group`,
`taxid`, `slen`, and the full nucleotide `sequence` — exactly the shape Regioneer's own
`reference_store` expects, and exactly what its in-silico-PCR engine needs (it scans
**full-length** templates for real primer binding sites itself; it does not take
pre-sliced V-region fragments as input, confirmed by reading `regioneer/R/ispcr.R`).

**Caveat found while confirming this:** the `raw_species_*` directories
(`phase4_locked_test/raw_species_test/`, `phase2_pilot/raw_species/`,
`phase7_extensions/raw_species_hard/`, `raw_screen/`, `raw_screen2/`) are in gLM's
`.gitignore` — present on disk right now, but not version-controlled, not guaranteed to
stay there. **First real task: copy/archive these into this project before anything else,
with their own checksums**, rather than depend on them persisting in gLM's working
directory indefinitely.

## The full block universe (confirmed by reading each tier's own files directly)

**Development set, 31 blocks** (`phase2_pilot/blocks_full.json`) — made every design
decision in gLM's own study, so treat as the less independent tier here too:
acinetobacter, aeromonas, bacillus_cereus_group, bacteroides,
bifidobacterium_longum_subsp, bifidobacterium_species, bordetella, borrelia,
burkholderia, campylobacter, clostridium, corynebacterium, enterobacter, enterococcus,
escherichia_shigella, haemophilus, helicobacter, klebsiella, lactobacillus_vaginal,
legionella, leptospira, listeria, mycobacterium, neisseria, prevotella, pseudomonas,
salmonella_citrobacter, staphylococcus, streptococcus_mitis_group, vibrio, yersinia

**Locked-test set, 22 blocks** (`phase4_locked_test/accession_manifest.tsv`) — pre-declared
with zero family overlap with the development set:
acetobacteraceae, actinomyces, bartonella, brucella_ochrobactrum, comamonadaceae,
cutibacterium, flavobacteriaceae, francisella, fusobacterium, granulicatella,
leuconostoc, methylobacterium, nocardia, paenibacillus, porphyromonas,
proteus_morganellaceae, rhizobium_agrobacterium, rothia_micrococcaceae, sphingomonas,
stenotrophomonas, streptomyces, veillonella

**Hard panels, 15 blocks** (`phase7_extensions/hard_blocks.json`) — screened specifically
for difficulty using classical methods, spans clinical, environmental, and plant-pathogen
taxa:
bacillus_subtilis_subsp, bradyrhizobium, burkholderia_cepacia_complex,
campylobacter_jejuni_subsp, clostridium_botulinum_groups, lactobacillus_casei_group,
lactobacillus_delbrueckii_subsp, lactococcus_lactis_subsp, mycobacterium_abscessus_subsp,
nostoc_anabaena, pectobacterium_dickeya, pseudomonas_fluorescens_group,
salmonella_subspecies, streptococcus_dysgalactiae_subsp, xanthomonas_campestris_pv

68 blocks total (31+22+15; corrected from an earlier miscount of 30/67 -- caught by
independent review, see `results/` for the verification). Scope confirmed with the project
lead: run all of them, not a curated
subset — the data is already fetched for the full set either way, so narrowing wouldn't
save real cost, only comprehensiveness.

## Method

For each block, for each primer pair Regioneer's own manuscript already uses (V3-V4
Herlemann2011; V4 515F-806R / 515F-806RB Caporaso2012/Apprill2015 — starting with these two
for direct comparability to Regioneer's existing figures, not inventing new primer sets yet):

1. Run Regioneer's in-silico PCR against each block's full-length sequences.
2. Compute the resolvability verdict and ambiguity ceiling the same way Regioneer's engine
   already does for its own nine panels.
3. Report the calibrated required reference depth per block × region, the same quantity
   Figure 3 already reports for four blocks.

The resulting numbers sit next to gLM's own already-published classical-baseline (k-mer +
random forest) separability numbers for the same blocks — two independently-motivated,
non-ML operationalizations of "can these be told apart" (exact-match collision rate vs.
composition-based classification accuracy), on the same named literature claims.

## What's still open (engineering, not a project-lead decision)

- Confirm isolate/genome identity completeness per block before using any of them — gLM's
  own Phase 1 audit found this gap in the development-tier fetch pipeline specifically
  (genome/isolate identity not tracked there originally); the locked-test manifest already
  has `isolate_group` populated cleanly (confirmed above), development-tier data needs the
  same check before being trusted.
- Apply gLM's own haplotype/depth pre-check (unique sequence groups per class per region,
  checked before committing any compute) as the gating step before running Regioneer's
  engine on any one block — same discipline gLM used before committing fetch/embed compute,
  applied here before committing resolvability-engine compute instead.
- Decide, once real numbers exist, whether/how to frame disagreements between Regioneer's
  exact-match verdict and gLM's k-mer+RF verdict for the same block — agreement strengthens
  both methods' credibility; disagreement is a genuinely interesting finding about what the
  two operationalizations of "resolvable" actually measure, not a contradiction to paper
  over.

## Pre-registration discipline (matching both prior projects' own practice)

Commit the block list, primer pairs, and analysis plan above to version control before
running anything, the same way gLM's Phase 3 freeze and Regioneer's own DECISIONS.md
practice both already work — so the plan is checkable against git timestamps, not just
asserted.
