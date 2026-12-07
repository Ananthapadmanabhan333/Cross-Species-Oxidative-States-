# DNA-repair findings: D. radiodurans vs human

Reference run: `results/dna_repair/phase2/20261206T213822Z_3fcbccd87e1a/` (generated report:
`technical_report.md`). Seed-sensitivity runs: `20261206T213826Z_8b7f7856a1f4` (seed 1) and
`20261206T213828Z_333c074c6fa3` (seed 987654). Seed-set expansion run (GO seeds plus the DdrO/IrrE
regulon): `results/dna_repair/rdr_variant/phase2/`, see section 3.3. Input: Phase 1 run `20261102T161839Z_7128c0f5ca4e`
(`config/phase1_dna_repair.yaml`; STRING 12.5), re-verified by checksum before analysis.

The code and analysis parameters are identical to the oxidative-stress analysis
([PHASE2_FINDINGS.md](PHASE2_FINDINGS.md)); see [PHASE2_METHODS.md](PHASE2_METHODS.md). Every
number below comes from the run outputs. **These are computational candidate relationships. None
demonstrates biological equivalence, and none has been tested experimentally here.**

## 1. Data and coverage

Seeds are UniProtKB entries annotated with GO:0006281 (DNA repair), including descendant terms.
This gives a far better-balanced comparison than oxidative stress:

| | *D. radiodurans* (STRING 243230) | *H. sapiens* |
|---|---|---|
| seed records / mapped to STRING | 56 / 52 | 432 / 426 |
| edges at combined score ≥ 0.7 | 119 | 5,285 |
| isolated proteins | 11 | 23 |
| largest component | 41 | 400 |
| proteins with experimental-grade evidence (GO or curated) | 10 | 258 |

- **Unmapped seeds are reported, not substituted.** Four *D. radiodurans* and six human seeds have
  no STRING entry.
- **The bacterial seed set is more connected than size alone predicts.** Random 52-protein human
  subsets have a mean of 77 edges (95th percentile 116); the bacterial set has 119, more than
  95.3 % of the subsets. STRING's PPI-enrichment test is significant for both (the seeds share GO
  annotation, so this is expected).
- **Enlarging the network via orthology adds almost nothing.** The KO-projected coverage variant
  adds a single protein, so the GO-defined bacterial DNA-repair network is already near the
  coverage that orthology can provide.

## 2. Bacterial modules recover known repair pathways

Louvain at resolution 1.0 gives 5 non-singleton modules (mean ARI across 50 seeds 0.76; modularity
0.39). All 5 have FDR-significant enrichment against the seed background:

| module | members | top enrichment |
|---|---|---|
| base-excision repair | ung, nth, DR_0354, DR_2074, DR_2285, DR_2438, DR_2584, … | base-excision repair (FDR 3 × 10⁻⁴) |
| RecFOR recombination | recF, recO, recR, recG, recN, radA, ruvA, ruvC | DNA recombination; homologous recombination (dra03440) |
| nucleotide-excision repair | uvrA, uvrB, uvrC, mfd, ruvB, DR_A0188, DR_0856 | excinuclease repair complex; NER (dra03420) |
| replication / mismatch repair | polA, ligA, mutL, mutS2, mutM, ssb, sbcC, sbcD, … | DNA replication (FDR 0.023) |
| radiation response | recA, lexA, ddrA, ddrB, pprA | response to ionising radiation; response to desiccation |

The human network (9 non-singleton modules, mean ARI 0.64) separates into modules for the
Fanconi anaemia pathway and D-loop resolution, DNA replication, base-excision repair,
nucleotide-excision repair, translesion synthesis, and SMC5/6 cohesion, plus regulatory and
proteostasis groupings.

**Module correspondence is weakly discriminating.** The bacterial base-excision module matches the
human base-excision module best (core-term similarity 0.28). But the bacterial excision-repair and
recombination modules *also* match the human base-excision module best, not the human
nucleotide-excision or recombination modules. Shared generic repair terms dominate the module
profiles, so this layer says "DNA repair resembles DNA repair" more than it maps pathways one to one.

## 3. Network alignment

1,000 degree-preserving rewired networks per test; Holm adjustment over the five tests
(`cross_species/alignment_multiple_testing.tsv`).

| network, prior | edges conserved | rewired-null mean | p | Holm p |
|---|---|---|---|---|
| seed (119 edges), none (α = 1) | 114 | 110.1 | 0.068 | 0.14 |
| seed, homology (α = 0.8) | 87 | 77.4 | 0.004 | 0.012 |
| seed, homology (α = 0.5) | 89 | 75.5 | 0.001 | 0.005 |
| KO-projected (119 edges), none | 114 | 109.9 | 0.069 | 0.14 |
| KO-projected, shared KO (α = 0.8) | 109 | 93.9 | 0.001 | 0.005 |

- **Topology alone shows no significant conservation** (p = 0.07). A dense human network lets most
  small graphs align well, so 114 of 119 edges are conserved even for degree-matched random graphs.
- **Anchored on homologs, the full networks align better than chance**, and this survives Holm
  adjustment (p ≤ 0.012).
- **Earlier versions** used 100 rewired samples (p = 0.08 / 0.02 / 0.01, at the resolution limit
  of 1/101) and, before 2026-11-03, broke IsoRank near-ties by floating-point rounding.

### 3.1 The alignment signal comes from transferred and text-mined evidence

Both networks were rebuilt from STRING's per-channel scores (`robustness/`):

| evidence kept | D. radiodurans edges | human edges | p, α = 0.8 (Holm) | p, α = 0.5 (Holm) | KO-projected, α = 0.8 |
|---|---|---|---|---|---|
| all channels | 119 | 5,285 | 0.004 (0.012) | 0.001 (0.005) | 0.001 |
| no transferred evidence | 47 | 4,082 | 0.045 (0.22) | 0.14 (0.56) | 1.00 |
| no text mining | 36 | 3,110 | 0.35 (1.00) | 0.59 (1.00) | 0.65 |
| neither | 18 | 2,560 | 1.00 (1.00) | 0.96 (1.00) | 1.00 |
| experiments + co-expression only | 1 | 1,891 | not tested | not tested | not tested |

**The bacterial network is built mostly from evidence transferred from other organisms and from
text mining, and the homology-anchored conservation disappears without them.** The positive
alignment result is therefore a property of STRING's evidence transfer, not independent evidence of
conserved wiring. Topology alone gave p = 0.054 (Holm 0.26) on the direct-evidence network. The
recomputed combined score matches STRING's to within 0.001 for every *D. radiodurans* pair and
0.002 for every human pair, and the all-channel networks are identical to the main ones.

### 3.2 Known analogues, the EC-only baseline and predicted structure

Eight known non-homologous isofunctional pairs (Omelchenko et al. 2010) fall in this network:
mutM–NTHL1, mutM–OGG1, nth–NEIL1/2/3, DR_2584–MPG, DR_0354–TREX2 and DR_0354–RAD1.

| | pairs flagged | known analogues recovered |
|---|---|---|
| candidate-analogue rule | 90 | 7 of 8 |
| same complete EC, no detected homology | 40 | 7 |
| same EC sub-subclass, no detected homology | 115 | 7 |

AUC (known analogues vs all other pairs): full score 0.90, EC component only 0.92, without
literature components 0.94, without annotation components 0.80. Within the EC baseline, the full
score orders the known analogues better than EC alone (0.98 vs 0.85). **EC alone finds the known
analogues as well as the full score does; the other components order pairs that share an EC
number.** DR_0354–RAD1 is missed (no shared EC; `speculative`).

AlphaFold models compared with Foldseek (`results/structure/`): none of the 89 candidate-analogue
pairs with models (TM-score ≤ 0.42) or of the 8 known analogues is structurally similar, while all
5 ortholog controls are (median TM-score 0.83). Two of the 10 best-ranked distant-homolog pairs are
similar (helicase domains, local alignments only).

### 3.3 Deinococcus-specific factors and the expanded seed set

`evaluation/genus_specific_factors.tsv`: DdrA, DdrB and PprA are seeds (degree 3–4, all in the
radiation-response module). None has a detectable human sequence hit in STRING's homology table,
and their best human partner is SWI5 through shared GO annotation only (`shared_function_annotation`,
ranks 240–445). DdrA's only homologous partner is RAD52 (shared Pfam domain). DdrC, DdrD, IrrE and
DdrO are not GO "DNA repair" proteins and enter only with the expanded seed set.

Expanded seed set (`results/dna_repair/rdr_variant/phase2/`, GO seeds plus the DdrO/IrrE regulon):
75 bacterial proteins, 138 edges. Homology-anchored alignment p = 0.001 (Holm 0.005) with all
channels; without transferred evidence p ≥ 0.41, without text mining p ≥ 0.49, without either
(20 edges) homology priors p ≥ 0.99. No new candidate analogue (90, as before). DdrC and DdrO (no
edges) have no partner above `speculative`; DdrD and IrrE have only shared-annotation partners
(IrrE: the DNA-dependent metalloprotease SPRTN, shared GO terms only).

## 4. Candidate relationships

Eligible / all pairs per category:

| category | eligible / all |
|---|---|
| reciprocal-best-hit orthologs | 13 / 14 |
| KO-only orthologs | 2 / 2 |
| homologs | 267 / 302 |
| distant homologs (common fold only) | 1,083 / 1,157 |
| candidate analogues | 90 / 90 |
| shared function annotation | 305 / 328 |
| similar pathway role | 1,006 / 1,006 |
| speculative or unsupported | the remainder |

### 4.1 Orthologs and homologs: the conserved core

- **Reciprocal best hits include well-known ortholog pairs:**

  | D. radiodurans | human | rank |
  |---|---|---|
  | nth | NTHL1 | 2 |
  | DR_0354 | APEX1 | 4 |
  | DR_0715 | TDG | 6 |
  | DR_2285 | MUTYH | 7 |
  | DR_0467 | POLL | 11 |
  | recA | DMC1 | 30 |
  | DR_2074 | MPG | 33 |
  | ung | UNG | 82 |
  | polA | POLN | 91 |
  | mutL | MLH1 | 127 |

- **Homologs** include mutM with NEIL1/NEIL3 (ranks 3–5; the Fpg/Nei family), recA with RAD51
  (rank 169), DR_1289 (RecQ) with WRN (rank 40), and ddrA with RAD52 (shared Pfam domain). The last
  is consistent with the PubMed-recorded description of DR0423/DdrA as a homologue of eukaryotic
  Rad52 (Harris et al. 2004, [doi:10.1371/journal.pbio.0020304](https://doi.org/10.1371/journal.pbio.0020304)).
- **Two reciprocal best hits should not be read as orthologs.** ligA–RFC1 (bitscore 65.5; rank 478)
  most likely shares only a BRCT domain: ligA is a DNA ligase, RFC1 a clamp loader. The evidence
  integration ranks it low, but its category label is misleading. In addition, 9 of the 14
  reciprocal best hits fall in different KEGG KO groups. These include true orthologs such as
  mutL–MLH1, because KEGG often splits bacterial and eukaryotic members of one family. This is
  recorded as an uncertainty, not a contradiction.

### 4.2 Candidate analogues: convergent DNA glycosylases

These pairs have no homology signal at any tier (best hit, KO, PANTHER, Pfam, InterPro, common
fold) and share catalytic activity with independent support.

- **Oxidised-base glycosylases with different folds:**

  | D. radiodurans | human | rank |
  |---|---|---|
  | mutM (Fpg family) | NTHL1 (HhH-GPD family) | 26 |
  | mutM | OGG1 (HhH-GPD) | 47 |
  | nth (HhH-GPD) | NEIL3 (Fpg/Nei family) | 31 |
  | nth | NEIL1 | 52 |

  All share EC 4.2.99.18 (DNA-(apurinic or apyrimidinic site) lyase). The bacterial Fpg/MutM and
  the eukaryotic OGG1 both excise 8-oxoguanine, which makes them the clearest example of
  convergent function the pipeline recovers.
- **3-methyladenine glycosylases.** DR_2584 (EC 3.2.2.21) vs human MPG ranks 62.
- **Weak analogues, driven by broad EC numbers.** DR_0467 pairs with POLK, POLN and POLG (ranks
  79–118) on EC 2.7.7.7 (any DNA-directed DNA polymerase). mutM and nth pair with POLB on AP-lyase
  activity. These share an activity class, not a mechanism.
- **Correction: the ligases are not analogues.** I had expected ligA (NAD⁺-dependent) vs LIG1
  (ATP-dependent) to be the textbook case of unrelated isofunctional enzymes. The pipeline
  classifies the pair as `distant_homolog` (shared common-fold signature; rank 514), which is
  consistent with both ligase families sharing adenylation and OB-fold domains. The data were right
  and my prior framing was not.

### 4.3 Pathway-level analogy: bacterial vs eukaryotic excision repair

- **NER.** uvrA–XPC is `similar_pathway_role` (shared KEGG NER map, no shared function annotation;
  rank 2,771), and uvrB–ERCC2 is a distant homolog (both helicases; rank 621). The bacterial UvrABC
  and eukaryotic XPC/TFIIH systems perform the same pathway with largely different proteins. The
  pipeline places that analogy at the pathway level, where it belongs, not at the level of single
  enzyme pairs.
- **Recombination mediators.** recO–RAD52 is `similar_pathway_role` (rank 176), consistent with
  both acting in recombination without detectable homology.

### 4.4 Deinococcus-specific proteins and the curated evidence

The table `config/curated_evidence_dna_repair.tsv` holds 13 PubMed-verified findings for 7
proteins, curated at abstract level. All of the following is according to PubMed:

- **recA.** The rec30 mutant repairs few or no double-strand breaks (Daly et al. 1994,
  [doi:10.1128/jb.176.12.3508-3517.1994](https://doi.org/10.1128/jb.176.12.3508-3517.1994)).
  RecA's co-protease activity, not its recombination activity, may underlie radiation resistance
  (Satoh et al. 2002, [doi:10.1093/oxfordjournals.jbchem.a003066](https://doi.org/10.1093/oxfordjournals.jbchem.a003066)).
- **ddrA and ddrB.** Mutants are radiation- and/or mitomycin-sensitive (Harris et al. 2004; Selvam
  et al. 2013, [doi:10.1371/journal.pone.0069007](https://doi.org/10.1371/journal.pone.0069007)).
  A ddrB/recA double mutant is defective in fragment rejoining (Xu et al. 2010,
  [doi:10.1016/j.dnarep.2010.04.006](https://doi.org/10.1016/j.dnarep.2010.04.006)).
- **recN and uvsE.** Mutants are sensitive to DNA-damaging agents (Funayama et al. 1999,
  [doi:10.1016/s0921-8777(99)00044-0](https://doi.org/10.1016/s0921-8777(99)00044-0)) and to UV in
  a uvrA background (Earl et al. 2002, [doi:10.1128/jb.184.4.1003-1009.2002](https://doi.org/10.1128/jb.184.4.1003-1009.2002)).
- **pprA: mixed evidence.** PprA stimulates DNA end-joining by ligases, and pprA loss reduces
  radiation resistance (Narumi et al. 2004, [doi:10.1111/j.1365-2958.2004.04272.x](https://doi.org/10.1111/j.1365-2958.2004.04272.x)).
  However, ΔpprA repairs double-strand breaks efficiently, and its radiosensitivity is attributed to
  defective DNA segregation and cell division (Devigne et al. 2013,
  [doi:10.1016/j.dnarep.2013.01.004](https://doi.org/10.1016/j.dnarep.2013.01.004)). The pipeline
  records both and flags the contradiction. pprA's best human partner is SWI5, through shared GO
  annotation only (`shared_function_annotation`, rank 445); it has no homologous or analogous
  partner, which fits its genus-specific status. *Correction (2026-12-07):* earlier versions said
  that no pprA pair ranked above `speculative`.
- **lexA: contradicting evidence.** Neither lexA deletion nor non-cleavable LexA changes survival
  or double-strand-break repair after gamma irradiation (Jolivet et al. 2006,
  [doi:10.1111/j.1365-2958.2005.04946.x](https://doi.org/10.1111/j.1365-2958.2005.04946.x)). Its GO
  "DNA repair" annotation is not borne out by mutant data in this organism, and its pairs carry
  that contradiction.

## 5. Experimentally confirmed physical interactions (IntAct)

"All physical types" includes co-complex association (MI:0914); "binary" excludes it.

| | *D. radiodurans* | *H. sapiens*, all physical types | *H. sapiens*, binary only |
|---|---|---|---|
| physical interaction pairs between seeds | 0 | 1,087 | 368 |
| STRING edges (≥ 0.7) confirmed | 0 of 119 | 744 of 5,285 (14.1 %) | 272 (5.1 %) |
| STRING physical-subnetwork edges confirmed | 0 of 14 | 671 of 2,393 (28.0 %) | 248 (10.4 %) |
| IntAct pairs absent from the STRING graph | – | 343 (224 absent even at score ≥ 0.4) | |

Most human STRING edges are functional associations without a deposited physical interaction.
*Correction (2026-11-11):* earlier versions reported 431 edges (8.2 %) and 395 physical-subnetwork
edges (16.5 %), because IntAct complexes were de-duplicated by interaction id alone.
**No experimentally confirmed physical interactions exist for the bacterial repair proteins in
IntAct, BioGRID or MINT**, so the bacterial network is entirely functional-association based.

## 6. Robustness and evaluation

| check | result |
|---|---|
| Ranking weights (500 Dirichlet samples) | median Spearman 0.98 (5 %: 0.93); median top-20 overlap 0.70 (5 %: 0.50) |
| Leave one component out | top-20 overlap falls most without `homology` (0.35) and `ec` (0.55) |
| Similarity measure | top-20 overlap with Ochiai: 0.85 (simGIC), 0.50 (min); candidate analogues 67 / 90 / 108 |
| STRING threshold 0.4–0.9 | top-20 overlap with the 0.7 ranking 0.60–1.00 |
| Random seed (two alternatives) | top-20 overlap 1.0; score Spearman ≥ 0.9988 |
| Python hash seed (offline) | all 42 result tables byte-identical |
| Embeddings (NetMF) | link-prediction AUC 0.879 (human) and 0.728 (*D. radiodurans*), below Adamic–Adar (0.952 / 0.931). Not used. |
| Proxy (16 ortholog pairs; evaluable) | `role` (topology only, no leakage) AUC 0.46 on the 14 pairs with a role value: topology does not recover orthologs. Annotation components 0.83–0.97 (inflated by annotation transfer) |

**The top of this ranking is less stable than for oxidative stress.** Without the homology
component, only 35 % of the top 20 remain, because the top of the list is mostly orthologs. Read
individual ranks within their reported 5–95 % intervals.

## 7. Limitations

- **The curated evidence is selective.** It covers 7 bacterial proteins, at abstract level, from a
  targeted search. Findings whose abstracts give no locus tag (e.g. uvrA1/uvrA2) were not used.
- **Broad EC numbers inflate some "analogues"** (e.g. EC 2.7.7.7 for all DNA polymerases).
- **"No detected homology" cannot exclude very remote homology**, although common-fold signatures
  and predicted structures are now checked.
- **STRING edges are functional associations,** mostly transferred between organisms through
  orthology or text-mined; with direct evidence only, the bacterial network has 18 edges (1 from
  experiments and co-expression).
- **The known-analogue benchmark is small** (8 pairs here) and has no known negatives.

## 8. Proposed next steps

1. **Test the convergent glycosylase pairs.** Cross-complementation of a *D. radiodurans* mutM
   deletion with human OGG1, and of nth with NEIL1, under oxidative or ionising damage, measuring
   8-oxoG removal.
2. **Characterise the Deinococcus-specific factors against human end-processing proteins**
   (pprA, ddrA, ddrB). The current data give pprA only an annotation-level human partner (SWI5),
   and its mutant phenotype points to a segregation role.
3. **Extend curation to full texts and to human mutant phenotypes beyond GO.**
