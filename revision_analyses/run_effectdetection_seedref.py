#!/usr/bin/env python3
"""Release copy (paths point to this repository). POST HOC (added 2026-12-05, after the effect-detection results in REVISION_HALL_RESULTS.csv were known; not in PROTOCOL.md).

Effect detection on Hall: a predictor-free seed-class-change reference, and effect detection
restricted to pairs whose two sites have the same seed-match class (where that reference ties).
Reuses the data loading, bootstrap and weighted AUC of run_revision_analyses.py (same seed and B).
Output: REVISION_EFFECTDETECTION_SEEDREF.csv
"""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "frozen") + "/"
OUT = os.environ.get("REVISION_OUT", os.path.join(HERE, "..", "results"))
SEED = 26120301; B = 10000
hp = pd.concat([pd.read_csv(F + f) for f in ["HALL2025_REDUCED_PANEL_REPLAY_R1/04_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv",
     "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/06_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv", "TargetScanCNN/task3_hall_pair_results.csv"]])
hp["model"] = hp.model.replace({"miRBenchCNN_Manakov": "Manakov"})
h = pd.read_csv(os.path.join(HERE, "hall_site_features.csv")).set_index(["miRNA", "hall_site_id"])
base = hp[hp.model == "RNAduplex"][["pair_id", "miRNA", "pair_family", "site_A", "site_B", "determinate"]].set_index("pair_id")
ka = list(zip(base.miRNA, base.site_A)); kb = list(zip(base.miRNA, base.site_B))
for col in ["C", "P_wc"]:
    base[col + "_A"] = h[col].reindex(ka).values; base[col + "_B"] = h[col].reindex(kb).values
MODELS = ["RNAduplex", "RNAhybrid", "miRanda", "miRBind2", "Manakov", "Mimosa", "TargetScanCNN"]
dS = hp.pivot(index="pair_id", columns="model", values="DeltaS").loc[base.index]
dS["seedclass_ref"] = base.C_B - base.C_A          # predictor-free: change in seed-match class
dS["dP_wc"] = base.P_wc_B - base.P_wc_A            # pairing-loss reference
sameC = (base.C_A == base.C_B).values
sites = pd.Index(pd.unique(pd.concat([base.site_A + "@" + base.miRNA, base.site_B + "@" + base.miRNA])))
ia = sites.get_indexer(base.site_A + "@" + base.miRNA); ib = sites.get_indexer(base.site_B + "@" + base.miRNA); S = len(sites)
rng = np.random.default_rng(SEED); W = np.empty((B, len(base)))
for i in range(B):
    w = np.bincount(rng.integers(0, S, S), minlength=S); W[i] = w[ia] * w[ib]

def wauc(x, y, w):
    o = np.argsort(x, kind="mergesort"); x, y, w = x[o], y[o], w[o]
    ux, inv = np.unique(x, return_inverse=True)
    wp = np.bincount(inv, weights=w * y, minlength=len(ux)); wn = np.bincount(inv, weights=w * (1 - y), minlength=len(ux))
    cn = np.cumsum(wn) - wn
    return ((wp * (cn + 0.5 * wn)).sum()) / (wp.sum() * wn.sum())

lab = base.determinate.astype(bool).values.astype(float)
rows = []
for stratum, m in {"overall": np.ones(len(base), bool), "sameC": sameC}.items():
    for name in MODELS + ["seedclass_ref", "dP_wc"]:
        x = dS[name].abs().values; ok = m & np.isfinite(x)
        bs = np.array([wauc(x[ok], lab[ok], W[i, ok]) for i in range(B)])
        lo, hi = np.nanquantile(bs, [.025, .975])
        rows.append(dict(key=f"spec.auc.{stratum}.{name}", value=wauc(x[ok], lab[ok], np.ones(ok.sum())), n=int(ok.sum()),
                         n_pos=int(lab[ok].sum()), n_neg=int((1 - lab[ok]).sum()), ci_low=lo, ci_high=hi,
                         note="POST HOC; AUC of |dS|, determinate vs indeterminate; site-node bootstrap B=10000 seed 26120301"))
rows.append(dict(key="hall.n_sites_all_pairs", value=S, n=len(base), note="distinct sites in the 5,040 strict pairs"))
out = pd.DataFrame(rows); os.makedirs(OUT, exist_ok=True); out.to_csv(os.path.join(OUT, "REVISION_EFFECTDETECTION_SEEDREF.csv"), index=False)
print(out[["key", "value", "n", "n_pos", "n_neg", "ci_low", "ci_high"]].to_string(index=False))
