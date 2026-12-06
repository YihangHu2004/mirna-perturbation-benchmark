#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Provenance record: builds hall_site_scores.csv from the context-level prediction files of the original runs,
# which are not part of this repository (paths below are those of the original workspace).
"""Site-level Hall scores for the seven predictors (mean over the 20 contexts), from the frozen context-level runs.
For the three probability-output models a logit-space site score is added (logit of each context probability,
clipped to [eps, 1-eps], then averaged). Output: hall_site_scores.csv. Added 2026-12-06."""
import numpy as np, pandas as pd, os
HERE = os.path.dirname(os.path.abspath(__file__))
T = "<original workspace>/"
TS = "<original workspace>/02_TargetScanCNN/scores/task3_hall_raw.csv"
src = {"RNAduplex": T + "HALL2025_REDUCED_PANEL_REPLAY_R1/01_raw_predictions/RNAduplex_context_predictions.csv",
       "RNAhybrid": T + "HALL2025_REDUCED_PANEL_REPLAY_R1/01_raw_predictions/RNAhybrid_context_predictions.csv",
       "miRanda":   T + "HALL2025_REDUCED_PANEL_REPLAY_R1/01_raw_predictions/miRanda_context_predictions.csv",
       "miRBind2":  T + "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/03_raw_predictions/miRBind2_context_predictions.csv",
       "Manakov":   T + "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/03_raw_predictions/MANAKOV_CONTEXT_PREDICTIONS.csv",
       "Mimosa":    T + "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/03_raw_predictions/Mimosa_context_predictions.csv",
       "TargetScanCNN": TS}
PROB = {"miRBind2", "Manakov", "Mimosa"}
out = []
for m, f in src.items():
    c = pd.read_csv(f); c = c[c.status == "SUCCESS"].copy()
    g = c.groupby(["miRNA", "site_id"])
    d = g.oriented_score.agg(S_mean="mean", n_contexts="size").reset_index(); d.insert(0, "model", m)
    if m in PROB:
        p = c.raw_score.astype(float)
        d["frac_contexts_saturated"] = g.raw_score.apply(lambda s: ((s <= 1e-6) | (s >= 1 - 1e-6)).mean()).values
        for eps, tag in [(1e-6, "S_logit_eps1e-6"), (1e-4, "S_logit_eps1e-4")]:
            q = p.clip(eps, 1 - eps); c[tag] = np.log(q / (1 - q))
            d[tag] = c.groupby(["miRNA", "site_id"])[tag].mean().values
    out.append(d)
out = pd.concat(out, ignore_index=True); out.to_csv(os.path.join(HERE, "hall_site_scores.csv"), index=False)
print(out.groupby("model").size())
