"""Prepare the STRING per-channel link tables used by the channel-robustness analysis.

STRING v12.5 publishes, per organism, protein.links.full files that give every evidence channel
separately (https://string-db.org/cgi/download, CC BY 4.0). The D. radiodurans file (3.8 MB) is
kept whole. The human file (117 MB) is too large for the repository, so only the rows whose two
proteins are both human seed proteins of a Phase 2 analysis are kept. The full files are
downloaded to data/raw/string_full/ (not committed) and their SHA-256 is recorded next to the
tables in data/string_channels/provenance.json.

    python scripts/extract_string_channels.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
VERSION = "v12.5"
URL = "https://stringdb-downloads.org/download/protein.links.full.{v}/{taxon}.protein.links.full.{v}.txt.gz"
RAW = ROOT / "data" / "raw" / "string_full"
OUT = ROOT / "data" / "string_channels"
PHASE2_CONFIGS = ["config/phase2_analysis.yaml", "config/phase2_dna_repair.yaml"]
USER_AGENT = "extremonet (research pipeline)"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(taxon: str) -> tuple[Path, dict]:
    url = URL.format(v=VERSION, taxon=taxon)
    path = RAW / url.rsplit("/", 1)[1]
    RAW.mkdir(parents=True, exist_ok=True)
    if not path.is_file():
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(request, timeout=600) as response, path.open("wb") as out:  # noqa: S310
            shutil.copyfileobj(response, out)
    return path, {"url": url, "file": path.name, "bytes": path.stat().st_size, "sha256": sha256(path),
                  "retrieved_at_utc": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat()}


def human_seed_ids() -> set[str]:
    ids: set[str] = set()
    for cfg_path in PHASE2_CONFIGS:
        p2 = yaml.safe_load((ROOT / cfg_path).read_text(encoding="utf-8"))
        p1 = yaml.safe_load((ROOT / p2["phase1"]["config"]).read_text(encoding="utf-8"))
        nodes = ROOT / p1["paths"]["processed_dir"] / p2["phase1"]["run_id"] / "homo_sapiens" / "nodes.tsv"
        ids |= set(pd.read_csv(nodes, sep="\t")["string_id"])
    return ids


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    provenance = {"string_version": VERSION, "licence": "CC BY 4.0 (STRING)", "files": {}}

    dr_path, dr_meta = fetch("243230")
    shutil.copyfile(dr_path, OUT / dr_path.name)
    provenance["files"][dr_path.name] = {**dr_meta, "content": "complete file"}

    hs_path, hs_meta = fetch("9606")
    seeds = human_seed_ids()
    name = f"9606.protein.links.full.{VERSION}.seed_subset.txt.gz"
    rows = 0
    with gzip.open(hs_path, "rt", encoding="utf-8") as src, \
            gzip.GzipFile(OUT / name, "wb", mtime=0) as raw_out:
        header = src.readline()
        raw_out.write(header.encode("utf-8"))
        for line in src:
            a, b = line.split(" ", 2)[:2]
            if a in seeds and b in seeds:
                raw_out.write(line.encode("utf-8"))
                rows += 1
    provenance["files"][name] = {"source": hs_meta, "content": "rows whose two proteins are both human seed "
                                 "proteins of the Phase 2 analyses", "seed_proteins": len(seeds), "rows": rows,
                                 "sha256": sha256(OUT / name)}
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
