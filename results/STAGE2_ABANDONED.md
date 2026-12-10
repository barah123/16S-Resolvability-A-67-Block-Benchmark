# Stage 2 (depth-sweep "required depth") abandoned, 10 Dec 2026

Kept for the record rather than deleted, per this project's own stated discipline of keeping
mistakes visible (matching gLM's own practice of keeping erratum notes rather than quietly
fixing and moving on).

## What was attempted

`scripts/02_depth_sweep.R` subsampled the target's isolate depth down from its full available
count, recomputing the collision deficit at each tested depth from Stage 1's cached PCR
observations, looking for the smallest depth at which the deficit crossed below the frozen
0.01 tolerance and stayed below it at every greater tested depth.

## Why it doesn't measure what it claims to

A rare colliding haplotype is, by construction, unlikely to appear in a small random
subsample of an already-collected pool. So the observed deficit at low simulated depth tends
to be optimistic (the problem variant simply wasn't drawn), rising toward the true value as
depth increases toward the full pool. The sweep's "stays below tolerance all the way to full
depth" test is close to tautological for any block that is resolvable at full depth: lower
simulated depth looks *even more* resolvable, so the method returned `required_depth = 1` for
nearly every resolvable block, rather than a real measure of how much data you'd need to
trust the conclusion.

## What the correct version would require

Read Regioneer's own `results/unseen_mass_calibrated.py` directly: the proper version is a
calibrated one-sided statistical bound (leave-one-block-out cross-validated margins, several
candidate forms), and its own docstring states **no form has been adopted** -- that choice is
explicitly left to the project lead. `abstain.R` confirms the shipped rule (D57) applies no
margin at all. This is unresolved methodology inside Regioneer's own project, on Regioneer's
own data; building it for a new 68-block taxon set would mean choosing among candidate bound
forms myself, which is exactly the kind of threshold decision reserved for the project lead,
not something to pick quietly here.

## What this project reports instead

Available depth and measured deficit at that depth, per block -- a measurement, not an
extrapolation past what the data shows. See `stageA_full_depth_all_tiers.csv`.

Raw sweep output (`stage2_depth_sweep_raw.csv`, `stage2_available_vs_required.csv`) is left
in place as a record of the attempt, not deleted, but is not used in any reported result.
