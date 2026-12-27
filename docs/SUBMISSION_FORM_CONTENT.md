# Submission form content — IEEE TNSE

Paste-ready text for the TNSE submission form. Drafted 2026-12-27.

---

## Where to submit

**Preprint (do this first): TechRxiv**
https://www.techrxiv.org

**Journal: IEEE TNSE Author Portal**
https://ieee.atyponrex.com/journal/tnse-cs

IEEE allows preprints posted before submission to an IEEE publication, and
TechRxiv is one of its two approved repositories. Posting first keeps the
record unambiguous.

---

## Title (plain text)

Network-Based Search for Functional Analogues of Deinococcus radiodurans Stress
Defences in Humans: Oxidative Stress and DNA Repair

## Manuscript category

Regular Paper.

## Keywords (5, their maximum)

Biological networks; network alignment; null models; functional analogy;
reproducibility

## Abstract (plain text, 200 words, no LaTeX)

Cross-species network alignment is widely used to find proteins that play
equivalent roles without shared ancestry. We ask how much of the conservation it
reports survives the controls that could explain it away. Using D. radiodurans
and human, we built STRING v12.5 functional-association networks of the
oxidative-stress and DNA-repair proteins of both species, aligned them with
IsoRank against 1,000 degree-preserving null networks with multiple-testing
correction, and ranked every cross-species pair with a transparent evidence
score. Topology alone showed no conservation. Homology-anchored alignment of the
DNA-repair networks did exceed the null (Holm-adjusted p <= 0.012), but the
signal vanished once the networks were rebuilt without the evidence STRING
transfers between orthologs or without text mining, which together supply most
bacterial edges. Against 24 curated non-homologous isofunctional enzyme pairs,
our evidence score recovered the same 11 as the enzyme-commission number alone,
helping only where that annotation was missing. No proposed analogue shared a
fold with its partner in AlphaFold models, whereas every ortholog control did.
We conclude that reported network conservation can be an artifact of a
database's orthology-based evidence transfer, and give a protocol separating the
two. All biological results are computational candidates; code, data and an
independent re-implementation are released.

---

## Cover letter

Dear Editor-in-Chief,

We submit our manuscript, "Network-Based Search for Functional Analogues of
Deinococcus radiodurans Stress Defences in Humans: Oxidative Stress and DNA
Repair," for consideration as a Regular Paper in IEEE Transactions on Network
Science and Engineering.

Cross-species network alignment is routinely used to argue that two species
organise a biological process in the same way. Our central result is that such a
claim can be an artifact of the source database rather than a property of the
biology. Aligning the DNA-repair networks of D. radiodurans and human, we
measured conservation significantly above a degree-preserving null
(Holm-adjusted p <= 0.012). When we rebuilt the same networks from STRING's
per-channel scores, excluding the evidence STRING transfers between orthologs,
the signal disappeared. The conservation was carried by the database's own
orthology-based evidence transfer, which is precisely the ancestry that
alignment is supposed to be independent of.

We think this is a network-science contribution rather than an application
report, and that it belongs in TNSE for three reasons. First, the journal's
scope explicitly covers biological networks. Second, the finding generalises:
any pair of species whose networks draw on transferred evidence is open to the
same artifact, so the channel-resolved test we describe applies well beyond this
species pair. Third, we provide the methodology to separate the two cases, not
just the observation that they differ — 1,000-sample degree-preserving nulls
with Holm and Benjamini-Hochberg correction across the alignment test family,
channel-resolved network variants, a known-analogue benchmark against curated
non-homologous isofunctional enzymes with an enzyme-commission-only baseline,
and a structural check of every proposed analogue against AlphaFold models.

We report negative results alongside positive ones. Topology alone showed no
conservation beyond degree-matched random graphs. Our integrated evidence score
recovered the same known analogues as the enzyme-commission number alone, and we
say so rather than presenting the score as an advance it is not.

The work is fully reproducible. Code, cached raw data, configuration files,
reference runs and complete result tables are public at
https://github.com/Ananthapadmanabhan333/Cross-Species-Oxidative-States-, with
checksummed inputs and byte-identical reruns. An independent re-implementation
of the main computations reproduces the reported numbers from the cached data.

In the interest of full transparency, the Acknowledgment section discloses that
Claude (Anthropic) was used to write the analysis software, run the analyses,
curate the literature evidence and draft the manuscript, under the direction of
the first author. The authors take responsibility for the content.

This manuscript is original, is not under consideration elsewhere, and has not
been published previously. A preprint is posted on TechRxiv. All authors have
approved the submission and declare no competing interests.

Thank you for your consideration.

Yours sincerely,
Ananthapadmanabhan D. S. and Pietro Hiram Guzzi

---

## Suggested reviewers

IEEE journals usually ask for 3–5. The researchers below work directly on the
methods or the biology this paper tests. **Look up current affiliations and
e-mail addresses from their institutional pages** — these are not recorded here,
and guessing an address risks the suggestion being discarded.

| Researcher | Relevance |
|---|---|
| Nataša Pržulj | Biological network alignment and graphlet-based topology; directly on the methodology |
| Roded Sharan | Comparative network biology and cross-species network comparison |
| Bonnie Berger | Co-author of IsoRank, the aligner we test and whose output we re-interpret |
| Michael Y. Galperin | Co-author of the non-homologous isofunctional enzyme analysis we use as ground truth |
| Christian von Mering | STRING; our central claim concerns how STRING's evidence channels behave |
| Michael J. Daly | D. radiodurans radiation resistance and Mn antioxidants, the biology under test |

**Conflict of interest — check before submitting.** Do not suggest anyone who
has co-authored with Prof. Guzzi, or shares his institution. In particular,
**Tijana Milenković is excluded**: she co-authored the network-alignment survey
we cite (ref. [9]) with Prof. Guzzi. Ask Prof. Guzzi to review this list for
other recent co-authors before you enter it — he will know of conflicts that are
not visible from the citation list.

---

## Things the form will ask for that are not in the PDF

- ORCID for **every** author. Required by TNSE. Register free at https://orcid.org
- Affiliations and contact details for both authors (these were removed from the
  manuscript, but the form still asks).
- Confirmation that the work is not under review elsewhere.
- Whether you want open access (US$2,995 APC for 2027) or traditional
  publication (no charge). TNSE is hybrid, so traditional is the default.
