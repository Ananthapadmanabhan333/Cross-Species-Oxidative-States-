# Response to the review (2026-12-07)

Each point of the review is quoted in short, followed by what was done and what it showed. All
numbers come from the release v0.5.0 reference runs (see the README); the manuscript
(`docs/overleaf/paper.tex`) has been revised accordingly.

## 1. STRING circularity, null resolution and multiple testing

> Rebuild both networks without the transferred and text-mining channels and run the IsoRank tests
> again. Raise the rewired nulls to at least 1,000. Correct for multiple testing.

**Done.** `src/analysis/channels.py` rebuilds both species' networks from STRING v12.5
`protein.links.full` scores, recomputing the combined score with STRING's combination rule
(validated: every *D. radiodurans* pair within 0.001 of STRING's own score, every human seed pair
within 0.002; the all-channel networks are identical to the main ones). Four variants remove, from
both species, the transferred channels, text mining, both, or everything except direct experiments
and co-expression. All rewired nulls now use 1,000 samples, and Holm and Benjamini–Hochberg
adjustments are reported for every family of tests.

**Result: the positive DNA-repair alignment does not hold up.** With all channels it survives Holm
adjustment (α = 0.8: p = 0.004, Holm 0.012; α = 0.5: p = 0.001, Holm 0.005; KO-projected:
p = 0.001, Holm 0.005). Without transferred evidence it falls to p = 0.045 (Holm 0.22) and 0.14,
and the KO-projected test to p = 1.00; without text mining no test is below p = 0.35; without both,
the homology-anchored tests give p ≥ 0.96. The bacterial DNA-repair network keeps 47, 36 and 18 of
its 119 edges in these variants, and 1 edge with experiments and co-expression only. The manuscript
now states that the conservation is a property of STRING's evidence transfer and text mining, not
independent evidence of conserved wiring (Results, "Does the alignment signal come from transferred
evidence?", Table IV; Discussion).

For oxidative stress, the bacterial network keeps 7, 5 and 5 of its 11 edges in the same variants
(0 with experiments and co-expression only). No test was significant in any variant after Holm
adjustment (smallest p = 0.025, Holm 0.12); with all channels, only the orthology-defined
KO-prior alignment reached p = 0.010 (Holm 0.050).

## 2. Evaluation against known analogues and an EC-only baseline

> Use curated non-homologous isofunctional enzymes (Omelchenko et al. 2010) as positives. Add the
> baseline "same EC, no detected homology". Show what the other components add.

**Done** (`src/analysis/benchmark.py`, `config/known_analogues.tsv`). Each structural form of the
relevant EC nodes in Omelchenko et al. Table S2 is described by its defining Pfam families; pairs in
the same EC node but different forms are known analogues: 16 in oxidative stress (Fe/Mn vs Cu/Zn
SOD; OsmC-family vs thioredoxin-fold peroxiredoxins) and 8 in DNA repair.

| | oxidative | DNA repair |
|---|---|---|
| known analogues | 16 | 8 |
| candidate-analogue rule (pairs flagged / recovered) | 81 / 4 | 90 / 7 |
| same complete EC, no homology | 8 / 4 | 40 / 7 |
| same EC sub-subclass, no homology | 120 / 4 | 115 / 7 |
| AUC full score / EC only | 0.87 / 0.49 | 0.90 / 0.92 |
| AUC without literature components | 0.74 | 0.94 |

**Result, and reframing.** Where both proteins carry an EC number, the EC baseline recovers the
known analogues as well as the full score; the candidate-analogue rule is that baseline plus a
filter. The other components order pairs that share an EC number (DNA repair, within the baseline:
AUC 0.98 vs 0.85) and find analogues without a shared EC annotation (the OsmC peroxiredoxins, found
through the literature and annotation components). The manuscript says so and reframes the
contribution as an evidence-graded comparison that tests every apparent correspondence against the
controls that could explain it away, not as a detector of analogy beyond EC (Results, "Known
analogues and the EC-only baseline", Table V; Discussion).

## 3. Structural support for "no homology"

> Run Foldseek on AlphaFold DB models of the candidate-analogue pairs.

**Done** (`scripts/structure_check.py`, results in `results/structure/`). AlphaFold models were
available for 105 of 112 proteins (none for six human selenoproteins and REV3L). Foldseek 11 was
run in exhaustive mode; TM-scores from its TM-align mode, E-values from its 3Di+AA mode.

**Result.** All 10 ortholog controls are structurally similar (median TM-score 0.83 and 0.89);
none of the 24 known analogues is (TM-score ≤ 0.42); and none of the candidate analogues with models
is (TM-score ≤ 0.43, no E-value below 10⁻³). The distant-homolog tier is only partly supported
(5 of 15 pairs similar), which the manuscript now states.

## 4. Results that match the motivation

> Report what the pipeline finds for each genus-specific factor; grow the seed set beyond GO terms.

**Done.** `evaluation/genus_specific_factors.tsv` reports DdrA–D, PprA, IrrE and DdrO in every run.
In the GO-defined DNA-repair network, DdrA, DdrB and PprA have no detectable human sequence hit; their
best human partner is SWI5 through shared GO annotation only, and DdrA's only homologous partner is
RAD52 (shared Pfam domain). This corrected an earlier statement that no PprA pair ranked above
"speculative".

The seed sets were expanded with the DdrO/IrrE radiation/desiccation response regulon
(`config/seeds_rdr_regulon.tsv`: the 33 genes Eugénie et al. 2021 assign to the DdrO regulon by
ChIP-seq, RNA-seq and motif, plus IrrE; 32 of 34 resolve in UniProtKB).

**Result.** The expansion enlarges the bacterial networks (oxidative stress: 16 → 47 proteins,
11 → 28 edges; DNA repair: 52 → 75 proteins, 119 → 138 edges) but changes no conclusion. Oxidative
stress still shows no alignment signal (topology p = 0.37; homology priors p ≥ 0.96; nothing
significant after Holm in any channel variant). The DNA-repair homology-anchored alignment again
reaches p = 0.001 (Holm 0.005) with all channels and again loses it without transferred evidence
(p ≥ 0.41) or text mining (p ≥ 0.49). No new candidate analogue appears. Of the added factors, DdrC
and DdrO (no edges) have no partner above "speculative"; DdrD and IrrE have only shared-annotation
partners (IrrE with the DNA-dependent metalloprotease SPRTN). The manuscript reports this per factor
(Results, "Deinococcus-specific proteins and an expanded seed set"): the public network and
annotation evidence identifies no human analogue for any of them.
