"""Print the numbers reported in the manuscript from Phase 2 runs (and a structure-check run).

    python scripts/summarise_runs.py <phase2_run_dir> [...] [--structure results/structure/<id>]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 30)
pd.set_option("display.max_rows", 200)


def show(run: Path) -> None:
    s = json.loads((run / "analysis_summary.json").read_text(encoding="utf-8"))
    print(f"\n=================== {run.as_posix()}")
    g = s["graph_statistics"]
    for k, v in g.items():
        print(f"  {k}: nodes {v['nodes']} edges {v['edges']} isolated {v['isolated_nodes']} "
              f"largest {v['largest_component_nodes']}")
    print("  alignment tests (rewired null, Holm, BH):")
    print(pd.DataFrame(s["alignment_multiple_testing"]).round(4).to_string(index=False))
    for r in s["alignment"]:
        if "p_vs_random_mapping" in r:
            print(f"    alpha {r['alpha']}: p_random {r['p_vs_random_mapping']:.4g}")
    cr = s.get("channel_robustness", {})
    if cr.get("enabled"):
        nets = pd.DataFrame(cr["networks"])
        print("  channel networks (edges):")
        print(nets.pivot(index="variant", columns="network", values="edges").to_string())
        tests = pd.DataFrame(cr["alignment_tests"])
        cols = [c for c in ("variant", "network", "alpha", "edges_in_dr", "edges_conserved",
                            "rewired_null_mean_conserved", "p_vs_rewired_null", "p_holm", "p_bh", "skipped")
                if c in tests]
        print(tests[cols].round(4).to_string(index=False))
        print("  combination check:", json.dumps(cr["combination_check"]))
    bm = s.get("known_analogue_benchmark", {})
    if bm.get("enabled"):
        print(f"  benchmark positives {bm['positives']} in {bm['ec_nodes_with_positives']} EC nodes; "
              f"candidate analogues {bm['candidate_analogues']} (meeting EC baseline "
              f"{bm['candidate_analogues_meeting_ec_baseline']})")
        print(pd.DataFrame(bm["rules"]).to_string(index=False))
        print(pd.DataFrame(bm["scores"]).round(3).to_string(index=False))
        pairs = pd.read_csv(run / "evaluation" / "known_analogue_pairs.tsv", sep="\t")
        print(pairs[["ec_node", "name_dr", "name_hs", "rank", "score", "category"]].round(3).to_string(index=False))
    gs = s.get("genus_specific_factors", [])
    if gs:
        cols = ["name", "in_seed_set", "degree", "best_human_hit", "best_hit_bitscore", "pairs_above_speculative",
                "homologous_partners", "best_supported_partner", "category", "rank", "finding"]
        print(pd.DataFrame(gs).reindex(columns=cols).to_string(index=False))
    cc = pd.DataFrame(s["category_counts"])
    print("  categories (eligible):", dict(zip(cc["category"], cc["eligible"])))
    ws = s["weight_sensitivity"]
    print("  weight sensitivity:", {k: v for k, v in ws.items() if not isinstance(v, (list, dict))})
    print("  proxy:", {k: (v.get("auc"), v.get("positives")) for k, v in s["proxy_evaluation"]["components"].items()})


def show_structure(path: Path) -> None:
    print(f"\n=================== {path.as_posix()}")
    print(pd.read_csv(path / "structure_summary.tsv", sep="\t").to_string(index=False))
    pairs = pd.read_csv(path / "structure_pairs.tsv", sep="\t", low_memory=False)
    cols = ["run", "selected_as", "dr_name", "hs_name", "category", "rank", "tm_shorter", "evalue", "prob",
            "structure_call", "low_confidence_model"]
    print(pairs[cols].round(4).to_string(index=False))


if __name__ == "__main__":
    args = sys.argv[1:]
    structure = None
    if "--structure" in args:
        i = args.index("--structure")
        structure = Path(args[i + 1])
        args = args[:i] + args[i + 2:]
    for a in args:
        show(Path(a))
    if structure:
        show_structure(structure)
