#!/usr/bin/env python3
"""Write the R3 completed-model freeze ledger without altering scored artifacts."""
from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


MODELS = [
    {
        "model": "RNAduplex",
        "model_version": "ViennaRNA Python bindings 2.7.0",
        "artifact_path": "environments/rnaduplex/lib/python3.12/site-packages/RNA/_RNA.cpython-312-darwin.so",
        "artifact_description": "runtime ViennaRNA native Python extension (no checkpoint)",
        "adapter_path": "adapters/rnaduplex_adapter.py",
        "score": "data/record_level_role_scores_rnaduplex.csv",
        "pairs": "data/record_level_wt_mut_pairs_rnaduplex_r2.csv",
        "environment_identity": "rnaduplex-viennarna-2.7.0-macos-arm64; Python 3.12.14",
        "scored_adapter_sha256": "fac8ea7cc9eb8119502bcae304fa75df71533b0bed94efc63232e8f5593f01a0",
    },
    {
        "model": "RNAhybrid",
        "model_version": "RNAhybrid 2.1.2",
        "artifact_path": "environments/rnahybrid/bin/RNAhybrid",
        "artifact_description": "compiled RNAhybrid executable",
        "adapter_path": "adapters/rnahybrid_adapter.py",
        "score": "data/record_level_role_scores_rnahybrid_r2.csv",
        "pairs": "data/record_level_wt_mut_pairs_rnahybrid_r2.csv",
        "environment_identity": "rnahybrid-2.1.2-macos-arm64",
        "scored_adapter_sha256": None,
    },
    {
        "model": "miRBind2",
        "model_version": "pairwise_onehot_model_20260105_200141",
        "artifact_path": "models/miRBind2/models/pairwise_onehot_model_20260105_200141.pt",
        "artifact_description": "official pairwise_onehot checkpoint",
        "adapter_path": "scripts/convert_mirbind2_output.py",
        "score": "data/record_level_role_scores_mirbind2.csv",
        "pairs": "data/record_level_wt_mut_pairs_mirbind2.csv",
        "environment_identity": "mirbind2-pytorch-2.5.1-macos-arm64; Python 3.12.14",
        "scored_adapter_sha256": None,
    },
]


def main() -> None:
    entries = []
    for item in MODELS:
        score = ROOT / item["score"]
        pairs = ROOT / item["pairs"]
        artifact = ROOT / item["artifact_path"]
        adapter = ROOT / item["adapter_path"]
        rows = list(csv.DictReader(score.open()))
        successes = sum(row["status"] == "SUCCESS" for row in rows)
        pair_rows = list(csv.DictReader(pairs.open()))
        adapter_used = item["scored_adapter_sha256"] or rows[0]["adapter_sha256"]
        entries.append({
            "model": item["model"],
            "model_version": item["model_version"],
            "artifact_or_checkpoint": {
                "path": item["artifact_path"],
                "description": item["artifact_description"],
                "sha256": sha256(artifact),
            },
            "adapter": {
                "path": item["adapter_path"],
                "sha256_used_for_scored_output": adapter_used,
                "sha256_current_at_freeze": sha256(adapter),
            },
            "environment_identity": item["environment_identity"],
            "input_sha256": rows[0]["input_sha256"],
            "record_level_score_file": {"path": item["score"], "sha256": sha256(score)},
            "pair_table": {"path": item["pairs"], "sha256": sha256(pairs)},
            "coverage": {
                "requests_expected": 3790,
                "requests_success": successes,
                "records_expected": 1895,
                "paired_records_success": sum(row["status"] == "SUCCESS" for row in pair_rows),
            },
        })
    out = ROOT / "FREEZE" / "current_completed_model_freeze.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({
        "freeze_scope": "R3 completed models prior to additional model work",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "models": entries,
    }, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
