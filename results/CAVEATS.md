# Caveats on `stageA_full_depth_all_tiers.csv`, from independent statistical review

Found by a statistician-agent audit, 10 Dec 2026, before any plotting or manuscript text.
Recorded here so they travel with the data rather than living only in chat history.

## 1. Thin-reference cells (`thin_reference_flag` column)

23 of the 49 cells that clear the 0.01 deficit tolerance (47%) do so at a target or
neighbour depth below 13 -- the one depth figure this project has independent evidence
for (Regioneer's D49 calibration of the deposits_16s tier, which matches this project's
data: standalone NCBI 16S records, not genome-extracted copies). Nearly all such cells show
deficit exactly 0, the signature of "didn't sample enough to find the collision," not
"no collision exists" -- the same under-sampling mechanism that sank the abandoned Stage 2
depth sweep (`STAGE2_ABANDONED.md`). Examples: *Legionella* (neighbour depth 2),
*Bartonella* (neighbour depth 4), *Porphyromonas* (neighbour depth 3), *Neisseria* (target
depth 234 but neighbour depth 4 -- a thin NEIGHBOUR hides a collision just as effectively as
a thin target). **Any reported count of "cells resolvable" must either exclude these or
report them separately; treating a flagged deficit-0 cell the same as an unflagged one
overstates confidence the data doesn't support.**

## 2. The 0.01 tolerance does not transport across this taxon universe, by Regioneer's own evidence

Regioneer's D50 (the four-block "required depth varies 25-fold" finding this project
generalizes) is itself a demonstration that the 0.01 tolerance's behavior is uncorrelated
with how well-studied a taxon is (r = -0.19) -- i.e. non-transportable even within four
taxa. This project spans 68 taxa, a wider range than D50 tested. **The 0.01 figure may be
reported as a labeled, descriptive reference point ("the same numeric yardstick Regioneer
uses elsewhere") but must not be presented as implying a known or calibrated error rate on
this population** -- that would require the D13-style depth calibration this project does
not have and did not attempt.

Separately: the audit could not trace "0.01" to explicit text at D28 in `DECISIONS.md` as
cited in Regioneer's own code comments (only D8 and D52 state "0.01" directly, for
different decisions). This is a pre-existing Regioneer citation looseness, not something
this project caused, but worth a direct question to Regioneer's own project lead before
the number is cited in any manuscript text as "D28's 0.01."

## 3. Deficit is a species-balanced average, not a worst-neighbour statistic

`collisions_build()` splits neighbour weight evenly across however many neighbour species
are declared (0.5 total, divided by neighbour count). Neighbour-species counts in this
dataset range 2-6. The same biological fact -- "the target shares one haplotype with one
specific neighbour species" -- produces a SMALLER measured deficit in a 6-neighbour panel
(that neighbour's weight budget: 0.5/6 ~ 0.083) than in a 2-neighbour panel (0.5/2 = 0.25),
purely from how many neighbours happened to be declared. This is Regioneer's own existing,
intentional design (prevents one numerous neighbour set from dominating), reused correctly
here, not a defect introduced by this project. **But cross-block deficit comparisons in any
write-up must say explicitly that deficit is a species-balanced average over the declared
neighbour set, not a worst-single-neighbour figure** -- panels with more neighbours
partially dilute any one problematic relationship relative to panels with fewer.

## 4. D50/Figure 3 itself may share Stage 2's abandoned bias -- not confirmed, flagged

Internal evidence in Regioneer's own `results/unseen_mass_calibrated.py` (which frames its
core quantity as `deficit_full - deficit_observed`, "the hidden deficit") and D52 suggests
D50's four published required-depth numbers (5, 8, 27, 115) may have been produced by the
same style of naive empirical depth-sweep this project's own Stage 2 found to be
under-sampling-biased and abandoned. The audit could not locate the exact script that
produced D50's table to confirm this directly -- this is a strong inference from
surrounding text, not a verified fact. **If this project's manuscript cites D50/Figure 3 as
clean prior art for "required depth," it should not be described as a settled, bias-free
precedent** -- say explicitly that whether it is free of the same bias is itself an open
question, rather than letting the two documents read as if Figure 3 already answered what
this project's own Stage 2 found troubling.
