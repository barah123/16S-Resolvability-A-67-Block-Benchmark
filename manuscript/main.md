# A cross-validated, reference-depth-aware benchmark of 16S rRNA resolvability across 68 bacterial taxon groups

[Author name(s) and affiliations to be confirmed before submission]

## Abstract

Choosing a 16S rRNA hypervariable region for amplicon sequencing is a routine decision, but
published comparisons disagree about which region best separates closely related bacteria,
and most such comparisons cover only a handful of genera or a single habitat. We applied an
existing, classical resolvability engine, which measures taxon separability from exact
sequence collisions rather than from a trained classifier, to 68 bacterial taxon groups
assembled by an independent companion project. Each group had one declared target species
and one or more declared neighbor species, drawn from real NCBI 16S rRNA gene records. We
measured resolvability at two established primer pairs, V3-V4 and V4, for every group, using
only each group's full available reference depth, and we disclosed rather than hid the cases
where that depth was too thin to trust the result. We also compared our engine's output
against an independently built ceiling computation from the companion project, at the one
region both pipelines score directly. Of 130 computable (block, primer pair) measurements,
49 cleared a pre-existing 0.01 collision-deficit tolerance, but 23 of those 49 (47%) did so
at a reference depth below the only independently calibrated depth figure available for this
kind of data, a pattern consistent with undetected rather than absent collisions. V3-V4
generally resolved taxa better than V4, matching prior region-comparison work, though 8
groups showed a reversal or a much sharper gap than the rest. Across 65 groups where both
pipelines produced a ceiling at V4, the two independently built computations agreed closely
(median absolute difference 0.010), which is evidence that both measure a shared, real
quantity rather than an artifact of either codebase. We conclude that reference depth, not
region choice alone, needs to be reported alongside any claim that 16S rRNA sequencing can or
cannot resolve a given pair of taxa, and we provide a reproducible, pre-registered record of
every analytic decision behind this conclusion.

## Introduction

Amplicon sequencing of the 16S rRNA gene remains one of the most widely used tools for
profiling bacterial communities, in part because it is inexpensive and in part because
decades of primer development have made several hypervariable regions routinely sequenceable
on short-read platforms. A researcher designing a new study must still choose which region to
sequence, and that choice is not neutral. Different regions carry different amounts of
taxonomic signal for different lineages, so a primer pair that cleanly separates two species
in one genus may fail to separate two species in another.

Several recent studies have measured this directly. Hrovat and colleagues compared the
resolving power of nine 16S variable regions against whole-genome phylogenies for 16
plant-associated bacterial genera, and found that no single region performed best across the
whole set: V1-V3 gave the strongest results for about half the genera, V6-V9 for four, and
V3-V4, often treated as a default choice, performed best in only one genus of the sixteen
tested [1]. Zhang and colleagues reached a similar conclusion from full-length PacBio
sequencing of the human skin microbiome, reporting that no single sub-region matched the
resolution of the complete 16S gene and explicitly stating that region choice for skin
microbiome work is not standardized [2]. Both studies are informative, but both are also
limited to one habitat or one set of related genera, which leaves open how general the "no
universal best region" conclusion is once many unrelated taxa are considered together.

A separate line of work has asked whether machine-learned representations of DNA sequence can
do better than classical sequence comparison at this same discrimination task. A pre-registered
benchmark comparing four pretrained genomic language models (DNABERT-2, DNABERT-S, HyenaDNA,
and Nucleotide Transformer v2) against simple k-mer counting on 16S target-versus-neighbor
discrimination found the two approaches statistically equivalent on a confirmatory, locked
test set, after correcting two analytic errors discovered during its own internal audit [3].
That project's main conclusion was about method choice, not region choice, but in the course
of building its benchmark it assembled and quality-controlled a large, taxonomically diverse
resource: 68 named bacterial taxon groups, each with a declared target species and one or more
declared neighbor species, drawn from real NCBI 16S rRNA gene records and organized into three
independently declared tiers (a 31-group development set, a 22-group locked confirmatory set,
and a 15-group set deliberately selected to be difficult). Several of these groups were chosen
specifically because they are discussed in the literature as hard or ambiguous cases for 16S-
based identification.

This combination of resources made a direct test possible that neither project on its own had
performed: applying a calibrated, reference-depth-aware resolvability measurement, built for a
different, narrower set of human-microbiome panels, to this much larger and more
taxonomically diverse group of 68 named taxa, and checking whether its output agrees with an
independently built computation of the same underlying quantity. We used an existing engine
that measures resolvability from exact sequence collisions in an in silico PCR simulation
rather than from a trained classifier's accuracy, and that explicitly reports when available
reference data are too thin to trust a result rather than returning an answer regardless
[4,5]. We did not build a new statistical model and we did not involve any genomic language
model; this is a classical, non-machine-learning analysis throughout.

This paper has three aims. First, we measure resolvability at two established primer pairs,
V3-V4 and V4, across all 68 taxon groups, using each group's full available reference depth.
Second, we compare our engine's ceiling value against an independently computed ceiling value
from the companion project, at the one region both pipelines score directly, to test whether
two separately built implementations of a similar underlying construction agree. Third, and
most important for how these results should be read, we disclose every case where available
reference depth is too thin to distinguish a genuinely resolved taxon pair from one that
merely looks resolved because too few sequences were available to reveal a collision.

## Materials and methods

### Taxon group data

All sequence data analyzed here were assembled by an independent companion project, not
collected for this study [3]. That project fetched full-length 16S rRNA gene records from
NCBI for 68 bacterial taxon groups, organized into three tiers that were declared before any
scoring took place: a 31-group development tier used to make design decisions, a 22-group
locked-test tier held out from every development decision, and a 15-group tier deliberately
screened to be difficult using classical methods alone. Each group names exactly one target
species and one or more neighbor species. Every record carries the declared species, an NCBI
accession, an inferred isolate group (intended to prevent one genome's sequence from being
counted more than once), an NCBI taxonomy identifier, the sequence length, and the full
nucleotide sequence. We copied these records verbatim into this project's own archive, with a
SHA-256 checksum computed for every file at the time of copying, so that the exact input to
every analysis below is fixed and independently checkable.

### Reference store construction

We mapped each raw record onto the column structure a pre-existing classical resolvability
engine requires [4]. The target species' label, isolate group, accession, and sequence
carried over directly. Three fields required by the engine's schema are not used anywhere in
its actual collision or ceiling computation, which we confirmed by reading the engine's source
code directly rather than assuming: the strand field (the engine searches both strands of
every sequence unconditionally, regardless of what is stored), the coordinate field (set here
to the full extent of each already-extracted record), and the provenance tier field (set to
the tier corresponding to standalone, curated 16S gene records rather than genome-extracted
copies, matching how these records were actually deposited at NCBI). Because the source
records do not carry an independently reconciled taxonomic crosswalk, we used each record's
own declared species name without further reconciliation, a limitation we return to in the
Discussion.

### Primer pairs

We scored every taxon group against two primer pairs already in use in a separate manuscript
built on the same resolvability engine, so that results here are directly comparable to that
prior work. The first, commonly called V3-V4, uses the forward and reverse oligonucleotides
originally designed by Herlemann and colleagues [6] and independently cataloged by Klindworth
and colleagues [7]. The second, commonly called V4, uses the forward and reverse
oligonucleotides from the Illumina MiSeq protocol described by Caporaso and colleagues [8].
We did not score a third available pairing that substitutes a later revision of the V4 reverse
primer [9], to keep the comparison with the prior manuscript exact. The companion project's
own taxon data are scored at single, discrete hypervariable regions (V1 through V9) rather
than at primer-defined spans, and it does not score a combined V3-V4 span; the cross-method
comparison described below is therefore limited to the V4 region, where both pipelines
produce a directly comparable number.

### Resolvability measurement

For each (taxon group, primer pair) combination, we ran the resolvability engine's in silico
PCR simulation once per primer pair across the full reference store, then built one
collision-weighted panel per taxon group from the target species and its declared neighbors.
The engine reports a ceiling value between 0 and 1, computed as the sum, over every observed
sequence, of that sequence's largest class-specific weight, divided by the total weight, with
half of the panel's weight assigned to the target species and the remaining half spread evenly
across the declared neighbor species. A ceiling of 1 indicates that no sequence is shared
between the target and any neighbor; lower values indicate that one or more sequences are
identical between the target and at least one neighbor, which no method that relies only on
that stretch of sequence can resolve. We report the deficit, defined as one minus the ceiling,
throughout.

We measured every taxon group at its full available reference depth, meaning every sequence
actually present for every declared member of the panel, with no subsampling. We did not
apply the engine's optional abstention rule, which assigns a three-state verdict
(resolvable, not resolvable, or insufficient evidence) using a minimum-depth gate calibrated
separately for five specific human-microbiome habitats [5]. None of the 68 taxon groups used
here belong to those five habitats, so applying that calibration would have meant using a
threshold validated for a different population. We report the measured ceiling and deficit
directly instead, which is a measurement rather than an extrapolation past what the data show.

### An abandoned attempt to estimate required reference depth

We initially attempted a second analysis, subsampling each target species' reference depth
downward from its full count and recording the depth at which the resulting deficit first
fell below the 0.01 tolerance and stayed below it at every larger depth tested. We abandoned
this analysis after recognizing that it is structurally biased: a rare sequence shared between
a target and a neighbor is, by construction, unlikely to appear in a small random subsample of
an already-collected pool, so the deficit measured at low simulated depth is optimistic and
rises toward the true value as simulated depth approaches the full available pool. A properly
calibrated correction for this bias exists in principle, built on a one-sided statistical
bound with several candidate forms, but its own documentation states that no candidate form
has been adopted even for the resolvability engine's own original data, and choosing one would
have meant making a threshold decision outside the scope of this paper. We report this
attempt and its abandonment here rather than omit it, consistent with the premise of the
paper: a result is only as trustworthy as the depth behind it, and that includes our own
results.

### Reliability flag

Because subsampling is not a valid way to estimate required depth, we instead flagged, rather
than filtered or corrected, every (taxon group, primer pair) cell in which either the target
species or the thinnest neighbor species had a reference depth below 13 isolate groups. This
figure is not invented for this paper; it is the one depth value with independent empirical
support from the source engine's own calibration work on a related, better-studied reference
population [5]. A flagged cell with a deficit near zero should be read as "not enough data
were available to detect a collision if one exists," not as a demonstrated absence of
collision.

### Cross-method comparison

The companion project computes its own ceiling value using the same underlying construction,
the sum of each observed sequence's largest class-specific weight divided by total weight,
applied across however many species a given taxon group declares rather than only to a
target-versus-pooled-neighbor split [3]. We treat this as a genuinely independent
implementation of a closely related quantity, built by a separate codebase for a separate
original purpose, rather than as a replication of our own method. For the 31 development-tier
groups, the companion project additionally reports a trained k-mer classifier's cross-
validated accuracy at the same single region, which is a realized classification performance
rather than a theoretical ceiling; we report this as a distinct, complementary quantity and we
did not use the locked-test or hard-panel tiers' classifier accuracy, because in those two
tiers it is evaluated at whichever region had the most cross-validation support in a given
fold, which frequently is not V4, and using it as if it were V4-specific would have compared
different regions under one column name.

### Reproducibility and review

The taxon group list, the two primer pairs, and the overall analysis plan were committed to
version control before any sequence data were copied into this project, and the raw archived
data and every analysis script are available in the same public repository (commit hashes and
exact file checksums are recorded there). Before any figure was produced, an independent
statistical review and an independent verification pass checked the analysis code against its
own documentation, recomputed every reported number directly from the underlying files, and
checked the reasoning behind the abandoned depth-sweep analysis described above. Two issues
found during that review, a book-keeping error in the total taxon-group count and a missing
combination script, were corrected before any figure was produced; the reliability flag
described above was added as a direct result of that review.

## Results

### Overview

Across the 68 taxon groups and two primer pairs, 136 (taxon group, primer pair) combinations
were possible, of which 130 produced a computable ceiling. The remaining 6 failed because the
in silico PCR simulation produced no usable product on at least one side of the panel: both
primer pairs failed completely for *Leptospira*, the V4 pair failed completely for *Borrelia*
(spirochete genera known to diverge from the primer sequences used here), and single-sided
failures occurred for *Actinomyces* at V3-V4 and for *Cutibacterium* at both pairs, in each
case because one side of the panel amplified almost nothing while the other side amplified
well. These are properties of the underlying sequences and primers, not analytic artifacts; we
confirmed this by checking that the engine's own failure codes, not a data-loading defect,
explain every one of the six cases.

Of the 130 computable cells, 36 sat essentially at the ceiling, with a deficit below 0.001,
and 49 cleared the pre-existing 0.01 deficit tolerance outright. At the other extreme, 25
cells showed a deficit of 0.3 or greater. The ten worst cells included *Mycobacterium
abscessus* subspecies at both primer pairs (deficit 0.487 at each, with the neighbor species
represented by only 6 isolate groups), *Bifidobacterium longum* subspecies at V4 (deficit
0.460), *Lactococcus lactis* subspecies at V4 (deficit 0.452) and at V3-V4 (deficit 0.399),
*Bacillus cereus* group at V4 (deficit 0.409), *Campylobacter jejuni* subspecies at V4
(deficit 0.404, with only one neighbor isolate group available) and at V3-V4 (deficit 0.387),
*Bacillus subtilis* subspecies at V4 (deficit 0.401), and *Aeromonas* at V4 (deficit 0.385).

### Region choice: V3-V4 generally outperforms V4, with notable exceptions

Among the 64 taxon groups for which both primer pairs produced a computable deficit, the large
majority showed a lower deficit at V3-V4 than at V4, consistent with the conclusion reached in
smaller, single-habitat comparisons that V3-V4 tends to carry more discriminating signal than
V4 alone [1,2]. Eight groups, however, showed a difference greater than 0.2 between the two
primer pairs. The sharpest was *Staphylococcus*, essentially fully resolved at V3-V4 (deficit
0.002) but poorly resolved at V4 (deficit 0.340). *Enterococcus* showed a similar pattern
(0.008 at V3-V4 against 0.326 at V4), as did *Mycobacterium* (0.123 against 0.374),
*Aeromonas* (0.139 against 0.385), the *Burkholderia cepacia* complex (0.087 against 0.308),
*Pectobacterium*-*Dickeya* (0.032 against 0.239), *Klebsiella* (0.123 against 0.325), and
*Bifidobacterium longum* subspecies (0.259 against 0.460). In every one of these eight cases,
V3-V4 was the better-resolving pair; we found no group in which V4 outperformed V3-V4 by a
comparably large margin.

### Cross-method agreement

For 65 of the 68 taxon groups, both our engine and the companion project's independently
built pipeline produced a ceiling value at V4. The two sets of values agreed closely: the
median absolute difference was 0.010, and the mean absolute difference was 0.029. Only 5 of
the 65 groups differed by more than 0.1: *Bordetella* (0.989 from this engine against 0.750
from the companion pipeline, a difference of 0.239), *Burkholderia* (0.821 against 0.605,
difference 0.216), *Pectobacterium*-*Dickeya* (0.761 against 0.571, difference 0.191),
*Enterococcus* (0.674 against 0.551, difference 0.123), and *Yersinia* (0.700 against 0.594,
difference 0.106). Three of these five, *Bordetella*, *Pectobacterium*-*Dickeya*, and
*Yersinia*, were flagged as thin-reference cells in our own analysis, meaning part of the
disagreement in those three cases may reflect depth sensitivity in our own measurement rather
than a true disagreement between methods.

One group illustrates how this cross-method check changes what can be said about a widely
discussed example. *Escherichia*-*Shigella*, probably the most commonly cited case of two
bacterial names that 16S rRNA sequencing cannot reliably separate, showed close agreement
across three independent measurements at V4: a deficit of 0.363 (ceiling 0.637) from our
engine, a ceiling of 0.594 from the companion project's independent computation, and a
realized k-mer classifier accuracy of 0.547 from the same project. All three numbers agree
that this pair is genuinely difficult to resolve at V4, which is the conclusion the wider
literature on this pair would predict, and none of the three shows the sharp disagreement we
had initially suspected from an earlier, less precise comparison during this project's
development.

For the 31 development-tier groups, where the companion project also reports a realized
k-mer classifier's cross-validated accuracy at V4 rather than only a theoretical ceiling, the
gap between that realized accuracy and the companion project's own ceiling was modest and
fairly consistent: the five largest gaps were *Bifidobacterium longum* subspecies (0.077),
*Bacillus cereus* group (0.058), *Staphylococcus* (0.053), *Enterobacter* (0.048), and
*Escherichia*-*Shigella* (0.047). No group showed a gap large enough to suggest that a trained
classifier was failing to reach a ceiling that both theoretical computations agreed should be
reachable.

### Reference depth drives a substantial share of apparent resolvability

Of the 49 cells that cleared the 0.01 deficit tolerance, 23 (47%) did so at a reference depth
below 13 isolate groups on the target side, the neighbor side, or both, the one depth figure
with independent calibration evidence available for this kind of data. Nearly all of these 23
cells showed a deficit of exactly zero. Representative examples include *Legionella* (target
depth 55, but only 2 neighbor isolate groups, deficit 0 at both primer pairs), *Porphyromonas*
(27 and 3, deficit 0), *Bartonella* (18 and 4, deficit 0), and *Neisseria*, where a deep target
side (234 isolate groups) was paired with only 4 neighbor isolate groups, again returning a
deficit of 0 at both primer pairs. In each of these cases, a thinly sampled side of the panel
cannot reveal a collision even if one exists in the broader population, so a deficit of zero
here should be read as "no collision was detectable with the data available," not as "no
collision exists."

## Discussion

The central, practical finding of this study is that a large share of apparently favorable
16S rRNA resolvability results depend on how much reference data happen to be available, not
only on which primer pair was used or which taxa were involved. Nearly half of the cells that
cleared an already-established tolerance in this dataset did so at a reference depth with no
independent calibration behind it, and almost all of those cells showed the exact signature
one would expect from under-sampling rather than from genuine separability. This is not a
criticism of the taxa involved or of the primer pairs tested; it is a statement about what the
available public reference data currently support. A deficit of zero computed from two
neighbor isolate groups is a different kind of claim than a deficit of zero computed from
two hundred, even though both are reported as the same number if the underlying depth is left
out of the report.

The region-choice result adds a second, related point. Consistent with two recent,
independent, single-habitat studies [1,2], no single primer pair resolved every taxon group
well here. V3-V4 outperformed V4 in the clear majority of cases, which matches the general
direction those studies reported, but the margin varied enormously, from negligible to a
difference of more than 0.3 in deficit for *Staphylococcus* and *Enterococcus*. A result drawn
from one or two genera cannot show whether this kind of wide, taxon-specific variation is the
rule or the exception; a result drawn from 64 taxonomically diverse groups makes a stronger
case that it is the rule.

The cross-method agreement result is, we think, the most reassuring finding in this study,
precisely because it was not guaranteed. Two independently written pipelines, built for two
different original purposes by two different sets of authors, computed closely agreeing
ceiling values for 65 taxon groups spanning clinical, environmental, and plant-pathogen
bacteria. A median absolute disagreement of 0.010 across that range of taxa is strong
evidence that both pipelines are measuring a shared, real quantity rather than an artifact
specific to either codebase. The five cases that did disagree by more than 0.1 are therefore
genuinely interesting rather than concerning; three of the five were already flagged in our
own analysis as resting on thin reference depth, which may fully or partly explain the
disagreement, and the remaining two, *Burkholderia* and *Enterococcus*, are plausible targets
for a closer, taxon-specific look in future work.

Two limitations bear directly on how these numbers should be compared across taxon groups.
First, the deficit reported here is a species-balanced average: half of the panel's weight is
assigned to the target and the rest is spread evenly across however many neighbor species a
given group happens to declare, so the same underlying collision between the target and one
problematic neighbor produces a smaller measured deficit in a panel with many declared
neighbors than in a panel with few. This is an intentional, pre-existing property of the
resolvability engine used here, not a defect introduced in this analysis, but it means the
deficit values reported above describe average separability from a declared neighbor set, not
a worst-single-neighbor statistic, and cross-group comparisons should be read with that in
mind. Second, this study used each record's declared species name as given by NCBI, without
an independent taxonomic crosswalk, and isolate group membership was inferred from each
record's own metadata rather than confirmed against an independent biosample registry. Both
choices follow directly from how the source data were assembled by the companion project and
are stated here rather than hidden.

A further limitation concerns the required-depth question this study deliberately left open.
We found, and abandoned, a biased method for estimating how much additional reference depth
would be needed to trust a currently thin result. A properly calibrated version of that
estimate exists in principle but has not been adopted even for the narrower population it was
originally built for, and adopting one of its candidate forms for the much broader set of taxa
studied here would have required a threshold decision outside this paper's scope. We note,
without being able to confirm it directly, that a previously published illustration of
required reference depth varying across a small set of taxa may rest on the same kind of
under-sampling bias described here; if so, that illustration and the present study's finding
about thin-reference cells are describing the same underlying phenomenon from two directions,
and a properly calibrated estimate of required depth remains a genuine, open problem for
future work rather than a solved one.

Finally, this study is entirely computational. No wet-laboratory amplification, sequencing,
or mock-community validation was performed, and the two primer pairs tested here do not cover
the full range of amplicons in current use. Differential primer performance across distant
lineages, such as the complete amplification failure observed for *Leptospira* and *Borrelia*
in this dataset, is itself informative, but a primer pair that performs poorly in silico could
in principle still be rescued by degenerate bases, mismatches tolerated in practice, or
protocol-specific adjustments not modeled here.

## Conclusion

Using an existing classical resolvability engine, we measured 16S rRNA resolvability at two
established primer pairs across 68 bacterial taxon groups spanning clinical, environmental,
and plant-associated bacteria, a larger and more taxonomically diverse set than prior
region-comparison studies have examined together. Two independently built computations of a
closely related quantity agreed closely across the large majority of these groups, which
strengthens confidence in both. V3-V4 generally resolved taxa better than V4, matching smaller
prior studies, but the margin varied widely enough that no fixed recommendation would serve
every taxon well. Most importantly, nearly half of the results that appeared to clear an
established resolvability tolerance did so at a reference depth with no independent
calibration behind it, and showed the pattern expected from under-sampling rather than
genuine separability. We therefore recommend that reference depth be reported alongside any
claim, in this study or elsewhere, that 16S rRNA sequencing can or cannot resolve a given pair
of bacterial taxa, and we provide a fully reproducible, pre-registered, and independently
reviewed record of the analysis behind this recommendation.

## Acknowledgments

[To be completed: acknowledgments, funding statement if applicable, per submission checklist.]

## Data and code availability

All raw archived sequence data, analysis scripts, intermediate results, and figures underlying
this manuscript are available in a public repository [10]. The underlying taxon group
sequence data were assembled by an independent companion project and are cited separately
[3]. The resolvability engine used throughout is from a separate software package, also
publicly available [4,5].

## References

1. Hrovat K, Dutilh BE, Medema MH, Melkonian C. Taxonomic resolution of different 16S rRNA
   variable regions varies strongly across plant-associated bacteria. ISME Commun.
   2024;4(1):ycae034. doi:10.1093/ismeco/ycae034

2. Zhang H, Wang X, Chen A, Li S, Tao R, Chen K, et al. Comparison of the full-length sequence
   and sub-regions of 16S rRNA gene for skin microbiome profiling. mSystems.
   2024;9(7):e0039924. doi:10.1128/msystems.00399-24

3. Appiah PY, Ortega-Santos CP, Perez-Losada M. Readout choice, not model choice, determines
   whether pretrained genomic language models help: a pre-registered benchmark on fine-scale
   16S rRNA discrimination. Zenodo; 2026. doi:10.5281/zenodo.24086465

4. [Regioneer engine citation: to be completed once the companion manuscript describing the
   resolvability engine has a stable citation (preprint or accepted manuscript). Do not
   submit without replacing this placeholder.]

5. [Regioneer abstention-rule and depth-calibration citation: as above, to be completed once
   available. Do not submit without replacing this placeholder.]

6. Herlemann DPR, Labrenz M, Jurgens K, Bertilsson S, Waniek JJ, Andersson AF. Transitions in
   bacterial communities along the 2000 km salinity gradient of the Baltic Sea. ISME J.
   2011;5(10):1571-1579. doi:10.1038/ismej.2011.41

7. Klindworth A, Pruesse E, Schweer T, Peplies J, Quast C, Horn M, et al. Evaluation of
   general 16S ribosomal RNA gene PCR primers for classical and next-generation
   sequencing-based diversity studies. Nucleic Acids Res. 2013;41(1):e1.
   doi:10.1093/nar/gks808

8. Caporaso JG, Lauber CL, Walters WA, Berg-Lyons D, Huntley J, Fierer N, et al.
   Ultra-high-throughput microbial community analysis on the Illumina HiSeq and MiSeq
   platforms. ISME J. 2012;6(8):1621-1624. doi:10.1038/ismej.2012.8

9. Apprill A, McNally S, Parsons R, Weber L. Minor revision to V4 region SSU rRNA 806R gene
   primer greatly increases detection of SAR11 bacterioplankton. Aquat Microb Ecol.
   2015;75(2):129-137. doi:10.3354/ame01753

10. [This project's own repository citation: mint a Zenodo DOI before submission, following
    the same process already completed for reference 3, then replace this placeholder.]
