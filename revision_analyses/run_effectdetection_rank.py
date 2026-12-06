#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Release copy (paths point to this repository). Scale-free effect detection on Hall (added 2026-12-06, after the probability-scale results were known).

|dS| compared across pairs with different WT sites is not invariant to monotone rescaling of a predictor's score
(e.g. probability vs logit). We therefore convert every site score -- predictor or predictor-free reference -- to its
percentile rank among the evaluation sites of the same miRNA, and compute the AUC of |rank(A) - rank(B)|
(determinate vs indeterminate pairs; ties 1/2). This metric depends only on the order of site scores.
Sensitivity: AUC of |dS| on the native scale, and on the logit scale for the three probability-output models.
Site-node bootstrap B=10000, seed 26120301, as in run_revision_analyses.py.
Site scores: hall_site_scores.csv (mean over the 20 contexts; logit columns for the probability-output models),
built from the frozen context-level runs. Output: results/REVISION_EFFECTDETECTION_RANK.csv
"""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "frozen") + "/"
OUT = os.environ.get("REVISION_OUT", os.path.join(HERE, "..", "results"))
SEED = 26120301; B = 10000
hp = pd.read_csv(F + "HALL2025_REDUCED_PANEL_REPLAY_R1/04_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv")
base = hp[hp.model == "RNAduplex"][["pair_id", "miRNA", "site_A", "site_B", "determinate"]].set_index("pair_id")
feat = pd.read_csv(os.path.join(HERE, "hall_site_features.csv")).rename(columns={"hall_site_id": "site_id"})
sc = pd.read_csv(os.path.join(HERE, "hall_site_scores.csv"))
ka = list(zip(base.miRNA, base.site_A)); kb = list(zip(base.miRNA, base.site_B))
evsites = pd.DataFrame(sorted(set(ka) | set(kb)), columns=["miRNA", "site_id"])

def site_table():
    t = {}
    for m, g in sc.groupby("model"):
        g = g.set_index(["miRNA", "site_id"])
        t[(m, "native")] = g.S_mean
        if g["S_logit_eps1e-6"].notna().all():
            t[(m, "logit_eps1e-6")] = g["S_logit_eps1e-6"]; t[(m, "logit_eps1e-4")] = g["S_logit_eps1e-4"]
    f = feat.set_index(["miRNA", "site_id"])
    t[("seedclass_ref", "native")] = f["C"]; t[("pairing_ref_wc", "native")] = f["P_wc"]
    return t
T = site_table()

def pct_rank(s):
    s = s.reindex(pd.MultiIndex.from_frame(evsites))
    return s.groupby(level=0).rank(pct=True, method="average")

lab = base.determinate.astype(bool).values.astype(float)
C_A = feat.set_index(["miRNA", "site_id"])["C"].reindex(ka).values; C_B = feat.set_index(["miRNA", "site_id"])["C"].reindex(kb).values
sameC = C_A == C_B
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
    return (wp * (cn + 0.5 * wn)).sum() / (wp.sum() * wn.sum())

ORDER = ["RNAduplex", "RNAhybrid", "miRanda", "miRBind2", "Manakov", "Mimosa", "TargetScanCNN", "seedclass_ref", "pairing_ref_wc"]
rows = []
for (m, scale), s in sorted(T.items(), key=lambda kv: (ORDER.index(kv[0][0]), kv[0][1])):
    variants = [("rank", pct_rank(s))] if scale == "native" else []
    variants += [(scale, s)] if not m.endswith("_ref") or scale != "native" else [("native", s)]
    for vname, v in variants:
        x = np.abs(v.reindex(ka).values - v.reindex(kb).values)
        for stratum, msk in [("overall", np.ones(len(base), bool)), ("sameC", sameC)]:
            ok = msk & np.isfinite(x)
            bs = np.array([wauc(x[ok], lab[ok], W[i, ok]) for i in range(B)])
            lo, hi = np.quantile(bs, [.025, .975])
            rows.append(dict(key=f"effdet.{vname}.{stratum}.{m}", value=wauc(x[ok], lab[ok], np.ones(ok.sum())), n=int(ok.sum()),
                             n_pos=int(lab[ok].sum()), n_neg=int((1 - lab[ok]).sum()), ci_low=lo, ci_high=hi,
                             note="AUC of |difference| of site scores; rank = within-miRNA percentile rank among evaluation sites; site-node bootstrap B=10000 seed 26120301"))
rows.append(dict(key="effdet.n_eval_sites", value=len(evsites), n=len(base), note="distinct sites in the 5,040 strict pairs"))
out = pd.DataFrame(rows); os.makedirs(OUT, exist_ok=True); out.to_csv(os.path.join(OUT, "REVISION_EFFECTDETECTION_RANK.csv"), index=False)
print(out[["key", "value", "ci_low", "ci_high", "n"]].to_string(index=False))
