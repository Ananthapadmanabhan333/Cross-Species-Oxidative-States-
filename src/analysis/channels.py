"""STRING evidence channels: rebuild networks from chosen channels only.

STRING's protein.links.full files give every evidence channel separately, with the evidence
transferred from orthologs in other organisms ("*_transferred") split out. The combined score is
recomputed here with STRING's own combination rule (combine_subscores.py, STRING v11 onwards):

  1. every channel score s (0-1) has the prior p = 0.041 removed: s' = (max(s, p) - p) / (1 - p);
  2. direct and transferred parts of a channel are joined: 1 - (1 - s'_direct)(1 - s'_transferred);
  3. channels are joined: S' = 1 - prod(1 - s'_channel);
  4. the prior is put back once: S = S'(1 - p) + p, to 1/1000.

STRING's rule also down-weights co-occurrence and text mining by the homology score. In the v12.5
full files that correction is already applied to the channel columns: applying it again reproduced
only 7 % of the 1,264 homologous D. radiodurans pairs, while leaving it out reproduces every pair
of the file to within 1/1000 (checked by `validate_combination`). It is therefore not applied here.
Dropping a channel sets its score to 0, which removes it from the product.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

PRIOR = 0.041

# channel -> (direct column, transferred column or None)
CHANNELS = {
    "neighborhood": ("neighborhood", "neighborhood_transferred"),
    "fusion": ("fusion", None),
    "cooccurrence": ("cooccurence", None),            # STRING's spelling
    "coexpression": ("coexpression", "coexpression_transferred"),
    "experiments": ("experiments", "experiments_transferred"),
    "database": ("database", "database_transferred"),
    "textmining": ("textmining", "textmining_transferred"),
}
SCORE_COLUMNS = [c for pair in CHANNELS.values() for c in pair if c] + ["homology", "combined_score"]

ALL_COLUMNS = [c for pair in CHANNELS.values() for c in pair if c]

# Evidence sets used in the robustness analysis. Each lists the columns that are kept.
VARIANTS = {
    # every channel: STRING's own combined score (the networks of the main analysis)
    "all_channels": ALL_COLUMNS,
    # no evidence transferred from orthologs in other organisms
    "no_transferred": ["neighborhood", "fusion", "cooccurence", "coexpression", "experiments", "database",
                       "textmining"],
    # no text mining (direct or transferred)
    "no_textmining": [c for c in ALL_COLUMNS if not c.startswith("textmining")],
    # neither transferred evidence nor text mining
    "direct_no_textmining": ["neighborhood", "fusion", "cooccurence", "coexpression", "experiments", "database"],
    # direct experimental and co-expression evidence only
    "direct_experiments_coexpression": ["experiments", "coexpression"],
}


def read_full_links(path: Path, node_ids: set[str]) -> pd.DataFrame:
    """Rows of a protein.links.full file whose two proteins are both in `node_ids`, each pair once."""
    keep = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().split()
        i1, i2 = header.index("protein1"), header.index("protein2")
        for line in handle:
            parts = line.split()
            a, b = parts[i1], parts[i2]
            if a < b and a in node_ids and b in node_ids:
                keep.append(parts)
    frame = pd.DataFrame(keep, columns=header)
    for col in SCORE_COLUMNS:
        frame[col] = frame[col].astype(int)
    return frame.sort_values(["protein1", "protein2"]).reset_index(drop=True)


def _prior_away(scores: np.ndarray) -> np.ndarray:
    return (np.maximum(scores, PRIOR) - PRIOR) / (1.0 - PRIOR)


def combined_score(frame: pd.DataFrame, kept_columns: list[str]) -> np.ndarray:
    """Combined score (0-1, truncated to 1/1000) from the kept channel columns only."""
    kept = set(kept_columns)

    def col(name: str | None) -> np.ndarray:
        if name is None or name not in kept:
            return np.zeros(len(frame))
        return _prior_away(frame[name].to_numpy(dtype=float) / 1000.0)

    one_minus = np.ones(len(frame))
    for direct, transferred in CHANNELS.values():
        one_minus *= (1.0 - col(direct)) * (1.0 - col(transferred))
    total = (1.0 - one_minus) * (1.0 - PRIOR) + PRIOR
    # STRING truncates to an integer per mille; a tiny epsilon keeps exact products such as
    # 0.7 from falling to 0.699 through floating-point representation.
    return np.floor(total * 1000.0 + 1e-9) / 1000.0


def validate_combination(frame: pd.DataFrame) -> dict[str, float]:
    """How closely the rule, with every channel kept, reproduces STRING's combined_score."""
    recomputed = np.round(combined_score(frame, VARIANTS["all_channels"]) * 1000).astype(int)
    diff = np.abs(recomputed - frame["combined_score"].to_numpy())
    return {"pairs": int(len(frame)), "exact": int((diff == 0).sum()), "within_1": int((diff <= 1).sum()),
            "max_abs_difference": int(diff.max()) if len(diff) else 0}


def variant_graph(nodes: list[str], frame: pd.DataFrame, kept_columns: list[str], threshold: float) -> nx.Graph:
    """Network over `nodes` (isolated nodes kept) with an edge where the score >= threshold. With every
    channel kept, STRING's own combined_score is used, so the network is exactly STRING's; otherwise
    the score is recomputed from the kept channels."""
    node_set = set(nodes)
    frame = frame[frame["protein1"].isin(node_set) & frame["protein2"].isin(node_set)]
    if set(kept_columns) == set(ALL_COLUMNS):
        scores = frame["combined_score"].to_numpy(dtype=float) / 1000.0
    else:
        scores = combined_score(frame, kept_columns)
    graph = nx.Graph()
    graph.add_nodes_from(sorted(node_set))
    mask = scores >= threshold - 1e-12
    for a, b, s in zip(frame["protein1"][mask], frame["protein2"][mask], scores[mask]):
        graph.add_edge(a, b, weight=float(s))
    return graph
