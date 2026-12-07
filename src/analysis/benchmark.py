"""Evaluation against known non-homologous isofunctional enzymes (Omelchenko et al. 2010).

Omelchenko, Galperin, Wolf & Koonin (Biol Direct 5:31, 2010; Table S2) list EC nodes whose
enzymes come in two or more structurally unrelated forms (different SCOP folds). Each form is
described here by the Pfam families that define it (config/known_analogues.tsv). A protein belongs
to a form if it carries one of the form's families and an EC number of the node (or, for a
node-specific family such as OsmC, the family alone), or if it is the protein Table S2 lists.
A D. radiodurans-human pair is a POSITIVE if both proteins are in the same EC node but in
different forms: a known analogue.

The benchmark asks two questions:
  1. Do the ranking and the candidate-analogue rule recover the positives?
  2. Do the components beyond EC add anything? The baseline "same EC, no detected homology"
     (complete EC, or same sub-subclass) is compared with the full score and with scores that
     leave out groups of components.
Pairs that are not positives are not known negatives: they are only "not in the benchmark".
AUC values therefore measure enrichment, not accuracy.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .ranking import COMPONENTS, score_matrix

ABLATIONS = {
    "full_score": [],
    "ec_only": [c for c in COMPONENTS if c != "ec"],
    "without_network_components": ["module", "role"],
    "without_literature_components": ["literature", "perturbation"],
    "without_annotation_components": ["go", "pathway"],
    "without_ec": ["ec"],
}


def _split(value: Any) -> set[str]:
    return {v for v in str(value).split(";") if v and v != "nan"} if isinstance(value, str) else set()


def load_forms(path: str) -> pd.DataFrame:
    forms = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    forms["signature_sufficient"] = forms["signature_sufficient"].str.lower().eq("yes")
    return forms


def assign_forms(proteins: pd.DataFrame, forms: pd.DataFrame) -> pd.DataFrame:
    """One row per protein and EC node it can be placed in; proteins matching two forms of the same
    node are reported as ambiguous and left out of the positives."""
    rows = []
    for p in proteins.itertuples():
        ecs, pfam, acc = _split(p.ec), _split(p.pfam), str(p.uniprot)
        for node, group in forms.groupby("ec_node", sort=True):
            member_ecs = set(group["member_ecs"].iloc[0].split(";"))
            matched = []
            for f in group.itertuples():
                listed = acc in set(filter(None, f.accessions.split(";")))
                by_family = bool(pfam & set(f.signatures.split(";"))) and (bool(ecs & member_ecs) or f.signature_sufficient)
                if listed or by_family:
                    matched.append(f.form)
            if matched:
                rows.append({"species": p.species, "string_id": p.string_id, "name": p.name, "uniprot": acc,
                             "ec_node": node, "form": matched[0] if len(matched) == 1 else "ambiguous",
                             "forms_matched": ";".join(matched), "has_node_ec": bool(ecs & member_ecs)})
    return pd.DataFrame(rows, columns=["species", "string_id", "name", "uniprot", "ec_node", "form",
                                       "forms_matched", "has_node_ec"])


def positive_pairs(assigned: pd.DataFrame, dr_key: str, hs_key: str) -> pd.DataFrame:
    dr = assigned[(assigned["species"] == dr_key) & (assigned["form"] != "ambiguous")]
    hs = assigned[(assigned["species"] == hs_key) & (assigned["form"] != "ambiguous")]
    merged = dr.merge(hs, on="ec_node", suffixes=("_dr", "_hs"))
    merged = merged[merged["form_dr"] != merged["form_hs"]]
    return merged.rename(columns={"string_id_dr": "dr_string_id", "string_id_hs": "hs_string_id"})[
        ["ec_node", "dr_string_id", "name_dr", "form_dr", "hs_string_id", "name_hs", "form_hs"]
    ].sort_values(["ec_node", "name_dr", "name_hs"]).reset_index(drop=True)


def _auc(scores: np.ndarray, labels: np.ndarray) -> float | None:
    """Mann-Whitney AUC with ties counted as one half; None if a class is empty."""
    pos, neg = scores[labels], scores[~labels]
    if len(pos) == 0 or len(neg) == 0:
        return None
    order = np.argsort(np.concatenate([pos, neg]), kind="mergesort")
    ranks = np.empty(len(order))
    allv = np.concatenate([pos, neg])[order]
    i = 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return float((ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg)))


def evaluate(ranked: pd.DataFrame, positives: pd.DataFrame, weights: dict[str, float]) -> dict[str, Any]:
    frame = ranked.copy()
    key = set(zip(positives["dr_string_id"], positives["hs_string_id"]))
    frame["is_positive"] = [(a, b) in key for a, b in zip(frame["dr_string_id"], frame["hs_string_id"])]
    no_hom = frame["homology_tier"].eq("none_detected")
    ec = frame["ec"].astype(float)
    rules = {
        "candidate_analogue_rule": frame["category"].eq("candidate_analogue"),
        "baseline_same_complete_ec_no_homology": no_hom & ec.eq(1.0),
        "baseline_same_ec_subsubclass_no_homology": no_hom & ec.ge(0.5),
    }
    n_pos = int(frame["is_positive"].sum())
    rule_rows = []
    for name, mask in rules.items():
        rule_rows.append({"rule": name, "pairs_flagged": int(mask.sum()),
                          "positives_recovered": int((mask & frame["is_positive"]).sum()), "positives": n_pos})

    values = frame[COMPONENTS].astype(float).to_numpy()
    w_base = np.array([weights[c] for c in COMPONENTS], dtype=float)
    eligible = frame["eligible"].to_numpy(dtype=bool)
    baseline_b = rules["baseline_same_ec_subsubclass_no_homology"].to_numpy()
    labels = frame["is_positive"].to_numpy()
    score_rows = []
    for name, dropped in ABLATIONS.items():
        w = np.where(np.isin(COMPONENTS, dropped), 0.0, w_base)
        score, _ = score_matrix(values, w)
        score = np.nan_to_num(score, nan=-1.0)
        rank = pd.Series(score).rank(method="average", ascending=False).to_numpy()  # ties share a rank
        score_rows.append({
            "score": name, "components_left_out": ";".join(dropped) or "none",
            "auc_positives_vs_all_pairs": _auc(score, labels),
            "auc_positives_vs_eligible_pairs": _auc(score[eligible], labels[eligible]),
            "auc_within_same_ec_no_homology_baseline": _auc(score[baseline_b], labels[baseline_b]),
            "median_rank_of_positives": float(np.median(rank[labels])) if n_pos else None,
            "pairs": int(len(score)),
        })

    detail = positives.merge(frame[["dr_string_id", "hs_string_id", "rank", "score", "eligible", "category",
                                    "homology_tier", "ec", "go", "pathway", "literature", "perturbation",
                                    "module", "role"]],
                             on=["dr_string_id", "hs_string_id"], how="left")
    candidates = frame["category"].eq("candidate_analogue")
    summary = {
        "positives": n_pos,
        "ec_nodes_with_positives": int(positives["ec_node"].nunique()) if n_pos else 0,
        "rules": rule_rows,
        "scores": score_rows,
        "candidate_analogues_meeting_ec_baseline": int((candidates & rules["baseline_same_ec_subsubclass_no_homology"]).sum()),
        "candidate_analogues": int(candidates.sum()),
        "note": "Non-positive pairs are not known negatives; AUCs measure enrichment of known analogues.",
    }
    return {"summary": summary, "pairs": detail}
