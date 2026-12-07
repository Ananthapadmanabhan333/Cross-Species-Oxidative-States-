# 6. Unresolved scientific limitations

## Must be resolved before submission

1. **Human verification.** The first author has not yet re-derived the key results personally.
   The manuscript does not claim otherwise.

Resolved in v0.4.0: IntAct counts (C1), coverage boundary (C2), accurate AI-use acknowledgment,
and citations for the background claims (report 3); the v0.4.0 manuscript compiles in Overleaf. Resolved in v0.4.1: the KEGG responses are
no longer redistributed (report 1); as a consequence, outside reproduction is byte-exact only
while KEGG serves the snapshot data. Addressed in v0.5.0 (external review, 2026-12-07): STRING
circularity measured with per-channel networks (items 7 and 11), 1,000 rewired samples and Holm/BH
adjustment (item 11), a known-analogue benchmark and EC-only baseline (item 9), an AlphaFold/Foldseek
structure check, and a seed-set expansion with the DdrO/IrrE regulon (item 8).

## Limitations of the study design (to be stated, not fixed)

6. **Functional associations, not physical interactions.** STRING edges combine co-expression, text
   mining, genomic context and transferred evidence. There are no experimentally determined physical
   interactions for the bacterial seed proteins in IntAct, BioGRID or MINT.
7. **Orthology transfer inside STRING.** Measured in v0.5.0: most bacterial edges come from
   transferred evidence or text mining (DNA repair: 119 edges, 18 without either, 1 from experiments
   and co-expression), and the homology-anchored DNA-repair alignment is no longer significant
   without them. The bacterial networks cannot be tested on direct evidence alone.
8. **Unequal coverage.** 16 vs 382 proteins for oxidative stress. GO annotation depth, not only
   biology, shapes the networks.
9. **Little ground truth for analogy.** The known-analogue benchmark (Omelchenko et al. 2010) gives
   24 pairs in five EC nodes and no known negatives; the ortholog proxy is evaluable only for DNA
   repair (16 positives; 14 for role similarity).
10. **A priori weights and thresholds.** The score weights and category thresholds are chosen,
    not learned. Top-20 lists depend moderately on the weights.
11. **Statistical resolution.** Since v0.5.0, 1,000 rewired samples (p >= 1/1001) and Holm/BH
    adjustment within each analysis.
12. **Curated evidence is selective.** 12 bacterial proteins, abstract level, targeted search; human
    perturbation evidence only from GO codes.
13. **Non-protein defences are outside the model.** The Mn²⁺–metabolite antioxidants suggested by
    the sodA studies cannot be represented in a protein network.
14. **No experimental validation.** All proposed analogues are hypotheses. The SOD1 complementation
    proposal must also deal with SOD1's dependence on the copper chaperone CCS.

## Parts of the research plan not done

15. Graphlet degree vectors; Leiden communities; module-preservation statistics; MAGNA++ or other
    aligners; cross-species embeddings; transcriptomic overlays; the human-genetics cross-check.
