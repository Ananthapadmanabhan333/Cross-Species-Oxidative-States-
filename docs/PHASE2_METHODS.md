# Phase 2 methods: cross-species analysis

The same methods are applied to both biological processes: oxidative-stress defence
(`config/phase2_analysis.yaml`) and DNA repair (`config/phase2_dna_repair.yaml`). Only the inputs,
output folder, curated evidence table and tracked reference pairs differ.

All parameters are in `config/phase2_analysis.yaml` and are copied into every run's
`config_used.yaml` and manifest. Every stochastic step derives its seed from `random_seed` with
SHA-256 (`derived_seed(master, name)`), so a run is fully determined by its config.

## 0. Inputs and their verification

Phase 2 reads the processed tables of one Phase 1 run (`phase1.run_id`). Before any analysis, every
Phase 1 output and raw API response listed in that run's manifest is re-checksummed; a mismatch
stops the run (exit code 4). Graphs at other thresholds are rebuilt offline from the stored STRING
records (retrieved at score ≥ 0.4) using the same Phase 1 QC and graph code.

New evidence is retrieved via the Phase 1 cached HTTP client (same modes, retries, provenance):

| source | endpoint | used for |
|---|---|---|
| STRING | `functional_annotation` | per-protein GO (Process, Function, Component), KEGG maps, Pfam, InterPro, Reactome terms |
| STRING | `homology_best` (both directions) | best Smith–Waterman hits; reciprocal best hits (RBH) |
| STRING | `ppi_enrichment` (each threshold) | test of seed-set connectivity vs random genome sets |
| UniProtKB | `stream` (same seed query, extra fields) | EC numbers, PANTHER families, Pfam, KEGG genes, PubMed ids |
| QuickGO | `annotation/search` (paged) | GO evidence codes and references for the seed terms and descendants |
| KEGG REST | `link/ko/<org>` (once per organism) | KEGG Orthology (KO) group of every gene |
| IntAct PSICQUIC | MITAB 2.5 query `idA:(...) AND idB:(...)` | experimentally determined interactions between seed proteins |
| curated table | `config/curated_evidence.tsv` | literature findings that GO evidence codes miss |

KEGG REST is called once per organism (`dra`, `hsa`) and cached. KEGG's terms allow free academic
use; commercial use needs a licence (https://www.kegg.jp/kegg/legal.html). Pathway maps come from
STRING's redistribution of KEGG.

**Curated evidence.** Each row of `config/curated_evidence.tsv` holds:

- the protein (which must be a node of its species' network; the run fails otherwise);
- the evidence type (`perturbation` or `biochemical`);
- the effect on the proposed role (`supports` or `contradicts`);
- the assay and a paraphrased finding;
- the PMID and DOI, and the curation basis (currently the PubMed abstract) and date.

Contradicting findings are kept, never filtered out.

## 1. Baseline topology (`analysis/topology.py`)

Node metrics: degree, weighted degree, unweighted and weighted clustering, betweenness and
closeness (edge length = 1 / combined score; closeness with the Wasserman–Faust component
correction), PageRank, k-core, component id and size. Percentile ranks are computed **within
species over connected nodes only**; isolated nodes get no percentiles and the class `isolated`.
Hubs are nodes at or above the `hub_percentile` degree percentile; bottlenecks are nodes at or
above the `bottleneck_percentile` betweenness percentile (Yu et al. 2007 classes). Guimerà–Amaral
within-module z-scores and participation coefficients use the primary Louvain partition.

Graph statistics are computed on the whole (disconnected) graph; path statistics on the largest
component. **Unequal coverage:** the larger network is subsampled `size_matched_samples` times to
the smaller network's node count, and the smaller network's statistics are located in that
distribution. This is descriptive context, not a hypothesis test.

## 2. Communities (`analysis/communities.py`, `analysis/enrichment.py`)

Weighted Louvain (`networkx.community.louvain_communities`) at each resolution in
`resolutions_for_stability`, with `n_seeds` runs per resolution. Stability = pairwise adjusted
Rand index (Hubert & Arabie 1985; checked against scikit-learn). The reported partition is the
medoid run, and node stability is the mean co-assignment frequency with the other members of that
node's module.

Enrichment: one-sided hypergeometric test of each module (size ≥ `min_module_size`) for each term
annotating ≥ `min_term_size` background proteins. Background = the species' whole seed network,
because a genome background would trivially "enrich" the GO terms used to select the seeds.
Benjamini–Hochberg FDR is applied across **all** tests of a species. Only FDR ≤ `fdr` is called
significant; overlap statistics elsewhere are explicitly descriptive.

## 3. Evidence profiles and similarity (`analysis/similarity.py`)

Per protein: GO BP+MF terms and KEGG map numbers (STRING; global/overview maps removed), InterPro
entries, EC numbers, PANTHER families and Pfam domains (UniProt), and QuickGO evidence. QuickGO
evidence is summarised as a literature level (1 = experimental code, 0.5 = phylogenetic,
computational or curator, 0.25 = electronic only), experimental PubMed references, a perturbation
flag (IMP/IGI/HMP/HGI) and NOT-qualified annotations, which are kept as contradictory evidence.
Curated findings add their PubMed reference and set the literature level to 1 when they support
the role. Each protein gets a **perturbation score** from all its perturbation evidence (GO codes
and curated rows): 1 if all of it supports the role, 0.5 if it is mixed, 0 if it only contradicts,
and missing if there is none. A pair's perturbation component is the mean over the proteins that
*have* perturbation evidence. An earlier rule gave 0.5 when only one protein had evidence, which
implicitly scored the other protein's missing evidence as negative.

Set similarity is IC-weighted, with IC(t) = −ln p(t) from both networks' annotation corpus and
shared information S = Σ IC(A∩B):

- `ochiai` (default): S / √(Σ IC(A) · Σ IC(B))
- `simgic`: S / Σ IC(A∪B) (Pesquita et al. 2008)
- `min`: S / min(Σ IC(A), Σ IC(B))

Ochiai is the default because annotation depth is highly unequal. Union normalisation gave the
*D. radiodurans* sodA – human SOD2 ortholog pair a GO similarity of 0.07, because SOD2 carries
hundreds of propagated terms. All three measures are run as a sensitivity analysis.

EC similarity: 1.0 for a shared complete EC number, 0.5 for a shared sub-subclass (three levels),
0.0 if both proteins have EC numbers but share no sub-subclass, and missing otherwise.

Homology tiers (first match wins):

| tier | score |
|---|---|
| reciprocal best hit (bitscore ≥ `min_homology_bitscore`) | 1.0 |
| shared KEGG Orthology (KO) group | 0.9 |
| shared PANTHER family | 0.8 |
| one-way best hit | 0.6 |
| shared Pfam domain | 0.5 |
| shared InterPro entry | 0.4 |
| shared common-fold signature only | 0.2 |
| none detected | 0.0 |

Every protein was searched, so "none detected" is an observation.

Two cautions apply to the homology tiers:

- **Frequent signatures form a separate, weak tier.** Pfam and InterPro entries carried by more
  than `max_signature_fraction` (default 5 %) of all network proteins, both species pooled, are
  common folds (P-loop NTPase, helicase domains, thioredoxin fold). Sharing only such a signature
  gives `shared_common_fold` (score 0.2) and the category `distant_homolog`, not full domain
  homology. Common folds are kept, not discarded, for two reasons:
  - they would otherwise inflate scores (e.g. RecA vs the helicase ZGRF1 via the P-loop fold);
  - discarding them turns true homologs into false "analogues": peroxiredoxin Q (DR0846) and
    GPX2 share only the thioredoxin-fold signature IPR036249, plus an EC sub-subclass and GO
    similarity 0.51, and would otherwise meet the candidate-analogue rule. (An earlier version of
    this document gave RecQ DR_1289 vs WRN as an example; in the reference data that pair shares a
    PANTHER family and is a homolog either way.)

  The common-fold signatures are listed in each report.
- **Different KO groups do not contradict a reciprocal best hit.** KEGG often assigns separate
  KO groups to the bacterial and eukaryotic members of one family; MutL/MLH1, for example, are
  K03572/K08734. Such a difference is therefore an uncertainty note, never contradictory evidence.
  Reciprocal best hits can also arise from a single shared domain: in the DNA-repair network,
  ligA–RFC1 (bitscore 65.5) most likely shares only a BRCT domain. The category label alone must
  therefore be read together with the score, the shared EC numbers and the shared domains. InterPro is included so that
"analogue" requires the absence of *any* shared signature (e.g. thioredoxin-fold peroxiredoxin
subfamilies with different Pfam models).

Role similarity is 1 − mean |Δ| over within-species percentiles of degree, betweenness and
closeness, plus clustering and participation coefficient. It is missing when either protein is
isolated, because isolation at a threshold partly reflects coverage. Module similarity compares the
"core terms" (carried by ≥ 50 % of members) of the two proteins' non-singleton modules.

## 4. Cross-species comparison

- **Annotation overlap:** term vocabularies per category (KEGG compared by map number); descriptive only.
- **Topology:** side-by-side statistics plus the size-matched context.
- **Module correspondence:** core-term similarity of every pair of non-singleton modules.
- **Alignment** (`analysis/alignment.py`): IsoRank (Singh, Xu & Berger 2008) with α ∈ `alphas`
  (α = 1 is topology only; α < 1 adds a homology prior from STRING bitscores), followed by greedy
  one-to-one matching. Scores are compared at 10 significant digits relative to the maximum, so
  near-ties that differ only by floating-point noise are broken by node order, not by the CPU's
  rounding. Edge conservation is compared with random one-to-one mappings (a weak
  baseline) and with **degree-preserving rewired copies of the source graph aligned the same way**,
  which tests whether the observed topology aligns better than chance graphs with the same degrees.

## 5. Candidate ranking (`analysis/ranking.py`)

All D. radiodurans × human node pairs are scored on eight components (`ec`, `go`, `pathway`,
`literature`, `perturbation`, `module`, `role`, `homology`).

```
score = Σ w_i s_i / Σ w_i      over components that are not missing
evidence_coverage = Σ w_i      over the same components
```

Missing evidence therefore never lowers a score. Pairs with coverage below
`min_evidence_coverage` are listed but not ranked; coverage is compared at 9 decimals, so a pair
exactly at the threshold is ranked. *Correction (2026-11-11):* earlier versions compared the raw
floating-point sum, and 0.15 + 0.10 + 0.10 + 0.10 summed to 0.44999999999999996, so 4 oxidative and
64 DNA-repair pairs at exactly 0.45 were left unranked (all `speculative`, scores ≤ 0.31). The
weights are set a priori, not fitted; their rationale is in the config.

Categories are assigned by fixed rules, independently of the score:

| category | rule |
|---|---|
| `ortholog_rbh` | reciprocal best hit |
| `ortholog_ko` | shared KEGG KO group, not a reciprocal best hit |
| `homolog` | PANTHER, one-way best hit, Pfam or InterPro tier |
| `distant_homolog` | only a common-fold signature in common |
| `candidate_analogue` | no homology, EC ≥ 0.5, and at least one of: pathway ≥ threshold, GO ≥ threshold, or experimental evidence for both proteins |
| `shared_function_annotation` | no homology, EC ≥ 0.5 or GO ≥ threshold |
| `similar_pathway_role` | no homology, pathway ≥ threshold only |
| `speculative` | no homology, only role or module ≥ 0.5 |
| `unsupported` | none of the above |

Every pair carries its supporting evidence, contradictory evidence, references (experimental GO
annotations), uncertainty notes and a category-specific proposed validation.

Reference pairs (`ranking.reference_pairs`) are well-known pairs whose ranks are tracked across
similarity measures for orientation. They are never used as ground truth.

Sensitivity analyses:

- Dirichlet perturbation of the weights: Spearman correlation, top-k overlap and 5–95 % rank interval per pair.
- Leave-one-component-out.
- Similarity measure (ochiai, simgic, min).
- STRING threshold: modules and roles recomputed at every sensitivity threshold.
- Random seed: separate runs with `--seed`, compared with `scripts/compare_phase2_runs.py`.

### Determinism

Python randomises string hashing per process, so set iteration order varies between runs. All
IC sums therefore run over sorted terms. Scores are rounded to 12 significant digits before
ranking, and ties are broken by protein identifiers with a stable sort. Tables and JSON summaries
are written with 12 significant digits. Outputs are byte-identical across `PYTHONHASHSEED` values
(each verification run uses a different random hash seed) and across CPU instruction sets (checked by forcing
OpenBLAS to Haswell and SkylakeX kernels). CI re-runs both reference analyses on a fresh Windows
machine and requires identical results.

## 5a. Experimentally confirmed physical interactions (IntAct)

STRING edges are functional associations. To mark which of them are *experimentally confirmed
physical interactions*, the pipeline queries IntAct (PSICQUIC, MITAB 2.5):

- **Query:** every interaction whose two partners are both seed proteins, in chunked
  `idA:(...) AND idB:(...)` queries, paged and cached.
- **What counts as physical:** the PSI-MI types physical association (MI:0915), direct
  interaction (MI:0407), association (MI:0914), covalent binding (MI:0195) and disulfide bond
  (MI:0408). Proximity labelling (MI:2364) and colocalisation are recorded but not counted.
- **Two definitions.** Association (MI:0914) places two proteins in the same complex without
  showing that they bind each other. Every count is therefore reported twice: for all physical
  types, and for the *binary* subset that excludes MI:0914 (`*_binary` columns and fields).
- **Complexes.** IntAct writes a complex as several binary rows that share one interaction id.
  Duplicates from overlapping query blocks are removed on (interaction id, partner A, partner B),
  so every pair in a complex is kept. *Correction (2026-11-11):* earlier versions de-duplicated on
  the interaction id alone, which kept one pair per complex and under-counted the human
  confirmations (oxidative stress 275 instead of 522 edges; DNA repair 431 instead of 744).
- **Self-interactions** are counted separately.
- **Output:** each STRING edge at the analysis threshold carries `intact_confirmed`,
  `intact_confirmed_binary`, the record count, detection methods, PubMed ids and the maximum IntAct
  MI-score. The summary reports the confirmed fraction of STRING edges and of STRING
  physical-subnetwork edges under both definitions, and the IntAct pairs that STRING lacks.

This is a reporting layer, not a ranking component. IntAct, BioGRID (PSICQUIC) and MINT hold
essentially no *D. radiodurans* interactions (IntAct and BioGRID: 0; MINT: 1 crystal-structure
complex outside the seed sets; checked 2026-11-02), so it cannot inform cross-species comparison.

## 5b. Coverage variant (`analysis/coverage.py`)

The KO-projected *D. radiodurans* network is built as follows:

1. Take every gene that KEGG assigns to a KO group carried by any human seed protein, together
   with the original seeds.
2. Map these genes with STRING `get_string_ids` (species 243230).
3. Retrieve their functional network at the Phase 1 retrieval score, then apply the Phase 1 edge
   QC at the primary threshold.

The variant is then aligned to the human network, with no prior (α = 1) and with a shared-KO prior
(α = 0.8), and both are tested against the same nulls as the main alignment.

The variant is defined by orthology, so it is used only to test whether the topology and alignment
conclusions depend on coverage. It is never used for candidate ranking. STRING transfers
association evidence between orthologs of different organisms, so edge conservation between
KO-orthologous pairs is partly built into the input scores.

## 6. Embeddings (`analysis/embedding.py`)

NetMF (Qiu et al. 2018) is the closed-form matrix DeepWalk factorises. It is deterministic and
needs only numpy. It is evaluated by held-out-edge link prediction within one species. The test
edges are removed *before* the embedding is computed (enforced by a test), and NetMF is compared
with common neighbours, Jaccard, Adamic–Adar and preferential attachment on the same splits.
Embeddings are never compared across species, because two independently factorised graphs do not
share a coordinate system. Rows of nodes without signal (e.g. isolated in the training graph) are
zero only up to SVD rounding, so rows with norm below 1e-9 of the largest are set to zero (cosine
0) instead of being normalised into arbitrary unit vectors; cosines are compared at 10 decimals. Graphs with fewer than `min_edges_for_evaluation` edges are not evaluated.

## 7. Evaluation

No ground truth for cross-species functional analogy exists, and none is invented. As a limited
proxy, the pipeline reports how well each component separates RBH ortholog pairs from other pairs
(AUC). An AUC is called evaluable only with ≥ 10 positives. Annotation components carry a leakage
flag, because GO and EC annotations are often transferred between homologs.

## 7a. Known-analogue benchmark (`analysis/benchmark.py`)

Omelchenko, Galperin, Wolf & Koonin (Biol Direct 5:31, 2010; Table S2) list EC nodes whose
enzymes come in two or more structurally unrelated forms. `config/known_analogues.tsv` describes
each form of the EC nodes present in our networks by the Pfam families that define it, with the
Table S2 entry number. A protein belongs to a form if it carries one of these families and an EC
number of the node; for a node-specific family (OsmC) the family alone is enough, and a protein
that Table S2 lists by accession is placed in its form directly. Proteins matching two forms of a
node are reported as ambiguous and left out. Peroxiredoxin (EC 1.11.1.15 in 2010) is matched
through EC 1.11.1.24–1.11.1.29, into which it was split in 2020.

A bacterial–human pair in the same EC node but in different forms is a **known analogue**. The
benchmark reports, per analysis:

- how many known analogues the candidate-analogue rule recovers, and two baselines:
  "same complete EC number, no detected homology" and "same EC sub-subclass, no detected
  homology" (the second is, by construction, a superset of the candidate-analogue rule);
- the AUC with which the full score, an EC-only score and scores that leave out the network
  components (module, role), the literature components (literature, perturbation), the
  annotation components (GO, pathway) or EC rank the known analogues, over all pairs, over
  eligible pairs and within the EC-baseline set; and the median rank of the known analogues.

Pairs that are not known analogues are not known negatives, so the AUCs measure enrichment.

## 7b. STRING channel robustness (`analysis/channels.py`)

STRING transfers association evidence between orthologs, so conserved edges between orthologous
pairs are partly built into the combined score. STRING v12.5 `protein.links.full` files give each
channel separately, with the transferred part split out (`scripts/extract_string_channels.py`
keeps the whole *D. radiodurans* file and the human rows among seed proteins in
`data/string_channels/`). The combined score is recomputed with STRING's rule: remove the prior
(0.041) from each channel, join direct and transferred parts, multiply over channels, add the
prior back once, truncate to 1/1000. In the v12.5 files the homology correction of co-occurrence
and text mining is already applied, so it is not applied again (applying it again reproduced only
7 % of the 1,264 homologous *D. radiodurans* pairs; leaving it out reproduces every pair within
0.001). With all channels kept, STRING's own combined score is used and the networks are checked to
be identical to the main ones.

Variants drop, from **both** species: transferred channels; text mining; both; or everything except
direct experiments and co-expression. Each variant network is thresholded at 0.7 and the main and
KO-projected alignment tests are repeated with 1,000 rewired samples. A test is skipped when the
bacterial network keeps fewer than 5 edges. Outputs: `robustness/channel_networks.tsv`,
`robustness/channel_alignment_tests.tsv`, `robustness/channel_combination_check.json`.

## 7c. Multiple testing

The rewired-null alignment tests of one analysis (main and KO-projected network, every α) form one
family. `cross_species/alignment_multiple_testing.tsv` gives Holm (family-wise error) and
Benjamini–Hochberg (false discovery rate) adjusted p-values. Each channel variant is a family of its
own. All rewired nulls use 1,000 samples, so the smallest attainable p is 1/1001.

## 7d. Deinococcus-specific factors and seed-set expansion

`evaluation/genus_specific_factors.tsv` reports, for DdrA–D, PprA, IrrE and DdrO: whether the
protein is a seed, its degree and module, its best human sequence hit, its homologous partners and
its best-ranked human partner above the speculative category, or that none exists.

The expansion variant (`config/phase1_*_rdr.yaml`, `config/phase2_*_rdr.yaml`) adds to the
GO-defined bacterial seeds the DdrO/IrrE radiation/desiccation response regulon
(`config/seeds_rdr_regulon.tsv`): the genes Eugénie et al. (Cells 10:2536, 2021, Table 2) place in
the DdrO regulon by ChIP-seq, DdrO-dependent induction and the RDR motif, and IrrE (Devigne et al.,
Mol Microbiol 96:1069, 2015). Genes are matched in UniProtKB by ordered locus name; ssb is listed as
DR_0099, its current locus tag, and mutS and helD, which have no UniProtKB or STRING entry for
strain R1, are reported as unresolved. Human seeds are unchanged.

## 7e. Structure check (`scripts/structure_check.py`)

Not part of the pipeline run, because Foldseek has no Windows build. For every candidate-analogue
pair, every known analogue, the 10 best-ranked distant-homolog pairs and 5 ortholog pairs (positive
control) of the given Phase 2 runs, the AlphaFold DB models (CC BY 4.0, first fragment, latest
version; files in `data/raw/alphafold/`, not committed) are compared with Foldseek 11 in
exhaustive mode. A pair is **structurally similar** if the TM-score normalised by the shorter
protein is ≥ 0.5 (Xu & Zhang 2010) or the Foldseek E-value is ≤ 1e-3, and **not similar**
otherwise. Similarity suggests remote homology; its absence supports, but does not prove,
independent origin. Results go to `results/structure/<timestamp>/` with model versions and SHA-256.
