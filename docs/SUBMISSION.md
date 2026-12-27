# Submission checklist — IEEE TNSE + preprint

Journal chosen: **IEEE Transactions on Network Science and Engineering** (TNSE),
agreed with Prof. Guzzi on 2026-12-26. Its scope names biological networks
explicitly; the other two he linked (TETC, TETCI) do not cover this work.

Manuscript: `docs/overleaf/paper.tex` → `docs/overleaf/paper.pdf` (10 pages).

## Order of operations

Post the preprint **before** submitting. IEEE allows authors to post anywhere
prior to submission to an IEEE publication; doing it first avoids any question
about what was posted when.

1. Post the preprint.
2. Submit to TNSE.

Author details are complete as of 2026-12-28.

## 1. Author details

Both affiliations are printed on page 1, as \thanks footnotes above the
\markboth block in paper.tex. Prof. Guzzi confirmed his own wording on
2026-12-28, so page 1 reads as it should.

The corresponding author's e-mail is in place. Page 1 is complete.

### Prof. Guzzi

Confirmed from the public ORCID registry on 2026-12-27, at his own suggestion.
A registry search for his name returns exactly one record, and its works list
(SL-GLAlign, multiple network alignment, connectomics) confirms it is the author
of ref. [9].

- **ORCID: 0000-0001-5542-2997**
- Department of Surgical and Medical Sciences, University of Catanzaro,
  Catanzaro, Italy
- Associate Professor

**Prof. Guzzi is the corresponding author** (decided 2026-12-27). His
institutional address outlasts the first author's college account, which stops
working after graduation, and the corresponding address stays in print for the
life of the paper.

He supplied **hguzzi@gmail.com** on 2026-12-28, and it is now printed in his
\thanks footnote on page 1. Enter the same address as corresponding author on
the TNSE form.

Note it is a personal address, not his unicz.it one. That is his choice and IEEE
accepts it; the advantage is that it survives a change of institution, which is
the reason the corresponding author is him rather than the first author.

### First author

Department of Computer Science and Engineering (Artificial Intelligence and
Machine Learning), Sree Chitra Thirunal College of Engineering,
Thiruvananthapuram, Kerala, India.

Supplied 2026-12-27. The department wording expands the shorthand given; check
it against how the college writes it. The city is given in its official form,
Thiruvananthapuram, rather than Trivandrum.

**ORCID: 0009-0001-2998-6120** (https://orcid.org/0009-0001-2998-6120)

Registered 2026-12-27 and verified public, with the education entry added.

One thing to fix on the record: it stores the whole name in the given-names
field, with family-name empty. Publishers build citation metadata from the
family name, so a blank one can produce a malformed citation when IEEE or
Crossref indexes the paper. Split it on the ORCID record into given names
"Ananthapadmanabhan" and family name "D. S." (or whichever is correct) before
submitting.

Both authors now have ORCIDs, so the submission form has everything it needs.

## 2. Preprint

IEEE's only officially approved third-party preprint repositories are
**arXiv** and **TechRxiv**.

**TechRxiv is closed to new submissions** as of 2026-12-27. Its front page
carries a notice that it is migrating to a new platform and that submissions are
temporarily closed, with no stated reopening date. Previously posted content and
DOIs remain live. Recheck https://www.techrxiv.org before assuming it is still
shut.

**Therefore: arXiv** (https://arxiv.org), the other approved repository.

- Primary category: `q-bio.MN` (Molecular Networks)
- Cross-list: `q-bio.QM` (Quantitative Methods)
- Comments field: `10 pages, 2 figures, 7 tables. Prepared for submission to IEEE Transactions on Network Science and Engineering.`

The comments field says *prepared for* submission, not *submitted*, because
the preprint goes up before the TNSE submission (see the order of operations
above). At the moment of posting the paper has not been submitted, and the
arXiv record is permanent. Edit the field to "Submitted to ..." on the day
the submission goes in, and add the DOI once it is accepted.

arXiv requires an endorsement for a first-time submitter in q-bio, which is
slow. **Prof. Guzzi is very likely to hold submission rights already**, so the
agreed plan (2026-12-27) is for him to post it as co-author, which bypasses
endorsement entirely.

### Order matters

IEEE's policy permits posting "anywhere, including TechRxiv or arXiv" *prior to*
submission. *After* submission the permitted venues narrow to personal,
employer, institutional or funder sites, and preprint servers are not named. So
the preprint should go up **before** the TNSE submission, not after. If the
order has to be reversed, ask the editor first.

### After acceptance

IEEE requires that any posted preprint be **replaced with the accepted version**
and carry an IEEE copyright notice. Do not skip this — it is a condition of the
preprint policy, not a suggestion.

## 3. TNSE submission

Portal: https://ieee.atyponrex.com/journal/tnse-cs

Requirements met by the current manuscript:

| Requirement | Limit | Ours |
|---|---|---|
| Page count, initial submission | 18 | 10 |
| Abstract length | 75–200 words | 197 |
| Keywords | up to 5 | 5 |
| Dedicated Related Work section | required | Section II |
| Comparison table of related work | required | Table I |
| Format | two-column IEEE template | IEEEtran journal class |

TNSE states that manuscripts not meeting these are rejected without review, so
the Related Work section and comparison table are not optional.

Still needed at submission: names, e-mails and contact details for all authors,
manuscript category, title, text-only abstract, and ORCIDs.

### Costs to expect

- **Mandatory overlength charge**: US$220 per printed page above 10 pages.
  Measured 2026-12-28 by inserting lines before the bibliography and
  recompiling: **12 added lines still fit; 13 spill to page 11.** That is
  roughly a fifth of a column in hand. Anything added during revision beyond
  that costs US$220 a page, so trim elsewhere when responding to reviewers.

  The measurement uses IEEEtran 2015/08/26 v1.8b, the class this paper
  compiles with. CTAN lists v1.8b as the current and only release since 2015,
  so IEEE's template ships the same class. IEEE's template zip was not
  downloaded and compiled, so a site-specific tweak on their side is not
  ruled out — but with 12 lines in hand, a small difference would not
  push the paper over.
- **Voluntary page charge**: US$110/page for the first ten pages. Not a
  condition of publication.
- **Open access (optional)**: US$2,995 APC for 2027 submissions. TNSE is hybrid,
  so traditional publication costs nothing. IEEE members get 5%, society members
  20%; discounts do not combine and do not apply to students.

## 4. Disclosure

The Acknowledgment section states that Claude wrote the analysis software, ran
the analyses, curated the literature evidence and drafted the manuscript under
the first author's direction, and that an independent re-implementation
reproduces the reported numbers from cached raw data. IEEE's AI policy is in
section 8.2.1 of the PSPB Operations Manual; check whether the submission form
asks for a separate AI-use declaration and answer it consistently with the
Acknowledgment.

## 5. Open item from the audit

The first author has not personally re-derived the key results. Prof. Guzzi may
reasonably ask for this before submission.
