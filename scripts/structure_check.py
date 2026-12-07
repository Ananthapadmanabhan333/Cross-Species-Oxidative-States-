"""Structural check of candidate analogues and distant homologs with Foldseek on AlphaFold models.

The candidate-analogue category rests on sequence- and domain-level searches failing to detect
homology, which can miss remote homologs (the LigA-LIG1 case). This script compares the predicted
structures of the two proteins of every selected pair:

  * every eligible candidate-analogue pair of each Phase 2 run given;
  * every known-analogue benchmark pair (Omelchenko et al. 2010), as a reference set;
  * the 10 best-scored distant-homolog pairs per run (independent support for that tier);
  * the 5 best-scored reciprocal-best-hit ortholog pairs per run (positive control).

Models are AlphaFold DB predictions (https://alphafold.ebi.ac.uk, CC BY 4.0), downloaded to
data/raw/alphafold/ (not committed; version and SHA-256 are recorded). Pairs are aligned with
Foldseek (van Kempen et al. 2024) in exhaustive mode, which scores every query-target pair.
A pair is called STRUCTURALLY SIMILAR if the TM-score normalised by the shorter protein is >= 0.5
(same fold; Xu & Zhang 2010) or the Foldseek E-value is <= 1e-3; otherwise NOT SIMILAR. Similar
structure suggests remote homology rather than convergence; dissimilar structure supports
independent origin but does not prove it (a shared domain can be missed in a multidomain protein).

Foldseek runs inside WSL on Windows (no Windows build exists) or natively on Linux/macOS.

    python scripts/structure_check.py <phase2_run_dir> [<phase2_run_dir> ...]
"""
from __future__ import annotations

import hashlib
import json
import platform
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "data" / "raw" / "alphafold"
OUT_BASE = ROOT / "results" / "structure"
API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
USER_AGENT = "extremonet (research pipeline)"
FOLDSEEK = "~/foldseek/bin/foldseek"
TM_SAME_FOLD = 0.5
EVALUE_SIGNIFICANT = 1e-3
N_DISTANT, N_ORTHOLOG = 10, 5
COLUMNS = "query,target,evalue,bits,prob,alntmscore,qtmscore,ttmscore,lddt,fident,alnlen,qlen,tlen"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def get(url: str, attempts: int = 5) -> bytes:
    """GET with a polite pause between requests and exponential back-off on failures."""
    for attempt in range(attempts):
        time.sleep(1.5)
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310 (fixed https host)
                return response.read()
        except (urllib.error.URLError, TimeoutError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code == 404:
                raise
            if attempt == attempts - 1:
                raise
            time.sleep(10 * 2 ** attempt)
    raise RuntimeError("unreachable")


def fetch_model(acc: str) -> dict:
    """Download the AlphaFold DB model of one UniProt accession (first fragment, latest version)."""
    MODELS.mkdir(parents=True, exist_ok=True)
    existing = sorted(MODELS.glob(f"AF-{acc}-F1-model_v*.pdb"))
    meta_path = MODELS / f"{acc}.json"
    if existing and meta_path.is_file():
        return json.loads(meta_path.read_text(encoding="utf-8"))
    try:
        entries = json.loads(get(API.format(acc=acc)))
    except urllib.error.HTTPError as err:
        return {"accession": acc, "available": False, "reason": f"AlphaFold DB API HTTP {err.code}"}
    entry = next((e for e in entries if e.get("uniprotAccession") == acc), entries[0] if entries else None)
    if entry is None:
        return {"accession": acc, "available": False, "reason": "no AlphaFold DB entry"}
    url = entry["pdbUrl"]
    path = MODELS / url.rsplit("/", 1)[1]
    path.write_bytes(get(url))
    time.sleep(0.2)
    meta = {"accession": acc, "available": True, "file": path.name, "url": url,
            "model_version": entry.get("latestVersion"), "model_created": entry.get("modelCreatedDate"),
            "mean_plddt": entry.get("globalMetricValue"), "sequence_length": len(entry.get("uniprotSequence", "")),
            "fragment_start": entry.get("uniprotStart"), "fragment_end": entry.get("uniprotEnd"),
            "sha256": sha256(path)}
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return meta


def select_pairs(run: Path) -> pd.DataFrame:
    ranked = pd.read_csv(run / "candidates" / "candidate_pairs_all.tsv", sep="\t", low_memory=False)
    ranked = ranked[ranked["eligible"]].sort_values("score", ascending=False)
    keep = ["dr_string_id", "dr_name", "dr_uniprot", "hs_string_id", "hs_name", "hs_uniprot", "category",
            "homology_tier", "score", "rank", "shared_ec"]
    parts = [ranked[ranked["category"] == "candidate_analogue"][keep].assign(selected_as="candidate_analogue"),
             ranked[ranked["category"] == "distant_homolog"].head(N_DISTANT)[keep].assign(selected_as="distant_homolog_top"),
             ranked[ranked["category"] == "ortholog_rbh"].head(N_ORTHOLOG)[keep].assign(selected_as="ortholog_control")]
    bench = run / "evaluation" / "known_analogue_pairs.tsv"
    if bench.is_file():
        pos = pd.read_csv(bench, sep="\t")[["dr_string_id", "hs_string_id"]]
    else:  # runs made before the benchmark existed: derive the known analogues the same way
        sys.path.insert(0, str(ROOT / "src"))
        from extremonet.analysis import benchmark
        proteins = pd.read_csv(run / "candidates" / "protein_evidence.tsv", sep="\t")
        assigned = benchmark.assign_forms(proteins, benchmark.load_forms(str(ROOT / "config" / "known_analogues.tsv")))
        pos = benchmark.positive_pairs(assigned, "deinococcus_radiodurans", "homo_sapiens")[["dr_string_id", "hs_string_id"]]
    allpairs = pd.read_csv(run / "candidates" / "candidate_pairs_all.tsv", sep="\t", low_memory=False)
    parts.append(allpairs.merge(pos, on=["dr_string_id", "hs_string_id"])[keep].assign(selected_as="known_analogue"))
    pairs = pd.concat(parts, ignore_index=True)
    pairs["run"] = run.relative_to(ROOT).as_posix()
    return pairs


def wsl_path(path: Path) -> str:
    drive, rest = path.drive.rstrip(":").lower(), path.as_posix().split(":", 1)[1]
    return f"/mnt/{drive}{rest}"


def run_foldseek(query_dir: Path, target_dir: Path, out_file: Path, extra: str = "") -> None:
    on_windows = platform.system() == "Windows"
    q, t, o = ((wsl_path(p) for p in (query_dir, target_dir, out_file)) if on_windows
               else (str(query_dir), str(target_dir), str(out_file)))
    cmd = (f"{FOLDSEEK} easy-search {q} {t} {o} /tmp/extremonet_foldseek_tmp --exhaustive-search 1 -e inf "
           f"--format-output {COLUMNS} --threads 8 -v 1 {extra}")
    full = ["wsl.exe", "-d", "Ubuntu", "--", "bash", "-lc", cmd] if on_windows else ["bash", "-lc", cmd]
    subprocess.run(full, check=True)


def main(runs: list[str]) -> int:
    run_dirs = [ROOT / r for r in runs]
    pairs = pd.concat([select_pairs(r) for r in run_dirs], ignore_index=True)
    accs = sorted(set(pairs["dr_uniprot"].dropna()) | set(pairs["hs_uniprot"].dropna()))
    print(f"{len(pairs)} pair rows, {len(accs)} proteins")
    models = pd.DataFrame([fetch_model(a) for a in accs])

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = OUT_BASE / stamp
    work = out / "_work"
    for sub in ("dr", "hs"):
        (work / sub).mkdir(parents=True, exist_ok=True)
    available = models[models["available"]].set_index("accession")
    for sub, col in (("dr", "dr_uniprot"), ("hs", "hs_uniprot")):
        for acc in sorted(set(pairs[col].dropna()) & set(available.index)):
            shutil.copyfile(MODELS / available.loc[acc, "file"], work / sub / f"{acc}.pdb")
    def search(name: str, extra: str = "") -> pd.DataFrame:
        path = work / name
        run_foldseek(work / "dr", work / "hs", path, extra)
        hits = pd.read_csv(path, sep="\t", header=None, names=COLUMNS.split(","))
        for col in ("query", "target"):
            hits[col] = hits[col].str.replace(r"\.pdb$", "", regex=True)
        return hits.sort_values("bits", ascending=False).drop_duplicates(["query", "target"])

    # 3Di+AA search (Foldseek's default, most sensitive to remote homology): E-value and probability.
    sensitive = search("foldseek_3di.m8")[["query", "target", "evalue", "bits", "prob", "lddt", "fident", "alnlen",
                                           "qlen", "tlen"]]
    # TM-align mode: global superposition, so TM-scores measure whole-fold similarity.
    tmalign = search("foldseek_tmalign.m8", "--alignment-type 1")[["query", "target", "alntmscore", "qtmscore",
                                                                    "ttmscore"]]
    best = sensitive.merge(tmalign, on=["query", "target"], how="outer")

    merged = pairs.merge(best, left_on=["dr_uniprot", "hs_uniprot"], right_on=["query", "target"], how="left")
    plddt = models.set_index("accession")["mean_plddt"] if "mean_plddt" in models else pd.Series(dtype=float)
    merged["dr_mean_plddt"] = merged["dr_uniprot"].map(plddt)
    merged["hs_mean_plddt"] = merged["hs_uniprot"].map(plddt)
    merged["models_available"] = merged["dr_uniprot"].isin(available.index) & merged["hs_uniprot"].isin(available.index)
    merged["tm_shorter"] = merged[["qtmscore", "ttmscore"]].max(axis=1)
    similar = (merged["tm_shorter"] >= TM_SAME_FOLD) | (merged["evalue"] <= EVALUE_SIGNIFICANT)
    merged["structure_call"] = "not_similar"
    merged.loc[similar, "structure_call"] = "similar"
    merged.loc[~merged["models_available"], "structure_call"] = "no_model"
    merged["low_confidence_model"] = (merged[["dr_mean_plddt", "hs_mean_plddt"]].min(axis=1) < 70)
    merged = merged.drop(columns=["query", "target"]).sort_values(["run", "selected_as", "rank"])

    summary = (merged.groupby(["run", "selected_as", "structure_call"]).size().unstack(fill_value=0)
               .reset_index())
    merged.to_csv(out / "structure_pairs.tsv", sep="\t", index=False, float_format="%.6g")
    models.to_csv(out / "alphafold_models.tsv", sep="\t", index=False)
    summary.to_csv(out / "structure_summary.tsv", sep="\t", index=False)
    foldseek_version = subprocess.run(
        ["wsl.exe", "-d", "Ubuntu", "--", "bash", "-lc", f"{FOLDSEEK} version"] if platform.system() == "Windows"
        else ["bash", "-lc", f"{FOLDSEEK} version"], capture_output=True, text=True).stdout.strip()
    (out / "parameters.json").write_text(json.dumps({
        "runs": runs, "foldseek_version": foldseek_version,
        "foldseek_command": f"easy-search --exhaustive-search 1 -e inf --format-output {COLUMNS} "
                            "(E-value and probability: default 3Di+AA alignment; TM-scores: --alignment-type 1)",
        "tm_same_fold": TM_SAME_FOLD, "evalue_significant": EVALUE_SIGNIFICANT,
        "distant_homolog_pairs_per_run": N_DISTANT, "ortholog_control_pairs_per_run": N_ORTHOLOG,
        "models": "AlphaFold DB (CC BY 4.0), first fragment, latest version; files in data/raw/alphafold/"},
        indent=2) + "\n", encoding="utf-8")
    shutil.rmtree(work)
    lines = [f"{sha256(p)}  {p.relative_to(ROOT).as_posix()}" for p in sorted(out.glob("*")) if p.is_file()]
    (out / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"results: {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
