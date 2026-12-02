#!/usr/bin/env python3
"""Build R3 cohort and request files from the recovered Gate-0 registry."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "input/GATE0_MECHANISTIC_IDENTIFIABILITY_V1/data/gate0_record_registry.csv"
OUT = ROOT / "input"

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()

def write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

with REGISTRY.open(encoding="utf-8-sig", newline="") as f:
    source = list(csv.DictReader(f))
cohort = [r for r in source if r["record_status_gate0"] == "ELIGIBLE"]
cohort.sort(key=lambda r: r["perturbation_id"])
assert len(cohort) == 1895, len(cohort)
assert sum(r["is_E0"] == "TRUE" for r in cohort) == 1696
assert sum(r["is_H3"] == "TRUE" for r in cohort) == 182
assert sum(r["is_H1"] == "TRUE" for r in cohort) == 10
assert sum(r["is_H2"] == "TRUE" for r in cohort) == 1
assert sum(r["is_H4"] == "TRUE" for r in cohort) == 0

cohort_fields = [
    "record_id", "source_record_id", "pmid", "mirna_raw", "mirna_sequence", "target_gene",
    "wt_sequence", "mut_sequence", "is_E0", "is_H1", "is_H2", "is_H3", "is_H4",
    "primary_gate0_stratum", "source_file_sha256", "source_row_number",
]
cohort_rows = [{
    "record_id": r["perturbation_id"], "source_record_id": r["source_record_id"], "pmid": r["pmid"],
    "mirna_raw": r["mirna_raw"], "mirna_sequence": r["mirna_sequence"], "target_gene": r["gene_normalized"],
    "wt_sequence": r["wt_sequence_normalized"], "mut_sequence": r["mut_sequence_normalized"],
    "is_E0": r["is_E0"], "is_H1": r["is_H1"], "is_H2": r["is_H2"], "is_H3": r["is_H3"], "is_H4": r["is_H4"],
    "primary_gate0_stratum": r["primary_gate0_stratum"], "source_file_sha256": r["source_file_sha256"],
    "source_row_number": r["source_row_number"],
} for r in cohort]
write_csv(OUT / "cohort_1895.csv", cohort_fields, cohort_rows)

request_fields = ["request_id", "record_id", "pmid", "mirna_sequence", "target_sequence", "role", "is_E0", "is_H3"]
requests = []
for r in cohort_rows:
    for role, target in (("WT", r["wt_sequence"]), ("MUT", r["mut_sequence"])):
        requests.append({"request_id": f"{r['record_id']}__{role}", "record_id": r["record_id"], "pmid": r["pmid"],
                         "mirna_sequence": r["mirna_sequence"], "target_sequence": target, "role": role,
                         "is_E0": r["is_E0"], "is_H3": r["is_H3"]})
assert len(requests) == 3790
write_csv(OUT / "requests_3790.csv", request_fields, requests)

# Deterministic, model-blind panel. Both role requests are included for each selected record.
e0 = [r for r in cohort_rows if r["is_E0"] == "TRUE"][:10]
h3 = [r for r in cohort_rows if r["is_H3"] == "TRUE"][:10]
smoke_ids = {r["record_id"] for r in e0 + h3}
smoke = [r for r in requests if r["record_id"] in smoke_ids]
assert len(smoke) == 40
write_csv(OUT / "smoke_requests_40.csv", request_fields, smoke)

manifest = {
    "dataset": "miRVerified_2026_v3 + Gate-0 cohort",
    "registry": str(REGISTRY.relative_to(ROOT)), "registry_sha256": sha256(REGISTRY),
    "cohort_n": len(cohort_rows), "request_n": len(requests), "smoke_record_n": 20, "smoke_request_n": 40,
    "strata": {"E0": 1696, "H1": 10, "H2": 1, "H3": 182, "H4": 0},
    "outputs": {n: sha256(OUT / n) for n in ("cohort_1895.csv", "requests_3790.csv", "smoke_requests_40.csv")},
}
(OUT / "input_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
print(json.dumps(manifest, indent=2))
