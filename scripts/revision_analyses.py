#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Revision analyses fixed in revision_analyses/PROTOCOL.md (added in v1.0.1).

1. Recomputes the Hall site sequence features (seed-match class, complementarity counts) from
   data/hall/ and checks them against revision_analyses/hall_site_features.csv, whose hash is in
   revision_analyses/PROTOCOL.sha256 (recorded before any outcome was computed).
2. Runs analysis A (effect detection), B (Hall check of the pairing-loss reference) and C (seed-then-
   pairing rule; not reported in the paper), plus the post hoc seed-class check of effect detection
   (not in the protocol), the post hoc rank-scale effect detection used in the paper, and compares results/ with expected/. Exit 1 on any difference.
"""
import importlib.util, os, subprocess, sys
import numpy as np, pandas as pd

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RA = os.path.join(H, "revision_analyses")
spec = importlib.util.spec_from_file_location("seq_features", os.path.join(RA, "seq_features.py"))
sf = importlib.util.module_from_spec(spec); spec.loader.exec_module(sf)
r = pd.read_csv(os.path.join(H, "data", "hall", "HALL_COGNATE_SEQUENCE_INPUT_REGISTRY.csv"))
r["C"] = [sf.seed_class(m, x) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
r["P_wc"] = [sf.pairs(m, x, sf.WC) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
r["P_wcgu"] = [sf.pairs(m, x, sf.GU) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
h = r.groupby(["miRNA", "hall_site_id"]).agg(site_class=("site_class", "first"), C=("C", "mean"), C_min=("C", "min"), C_max=("C", "max"),
                                             P_wc=("P_wc", "mean"), P_wcgu=("P_wcgu", "mean"), n_ctx=("C", "size")).reset_index()
f = pd.read_csv(os.path.join(RA, "hall_site_features.csv"))
ok = h.shape == f.shape and np.allclose(h.select_dtypes("number").values, f.select_dtypes("number").values) and (h.hall_site_id == f.hall_site_id).all()
print("Hall site features: " + ("match the protocol-hashed file" if ok else "MISMATCH"))
for s in ("run_revision_analyses.py", "run_task1_spr.py", "run_effectdetection_seedref.py", "run_effectdetection_rank.py"):
    subprocess.run([sys.executable, os.path.join(RA, s)], check=True, stdout=subprocess.DEVNULL)
for fn in ("REVISION_HALL_RESULTS.csv", "REVISION_TASK1_SPR.csv", "REVISION_EFFECTDETECTION_SEEDREF.csv", "REVISION_EFFECTDETECTION_RANK.csv"):
    a = pd.read_csv(os.path.join(H, "expected", fn)); b = pd.read_csv(os.path.join(H, "results", fn))
    m = len(a) == len(b) and (a.key.values == b.key.values).all() and all(
        np.allclose(a[c].astype(float), b[c].astype(float), rtol=0, atol=1e-9, equal_nan=True) for c in ("value", "n", "ci_low", "ci_high"))
    print(f"{fn}: {len(b)} rows; " + ("match expected/" if m else "MISMATCH")); ok &= bool(m)
sys.exit(0 if ok else 1)
