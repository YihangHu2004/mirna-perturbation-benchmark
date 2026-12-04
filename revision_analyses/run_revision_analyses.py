#!/usr/bin/env python3
"""Release copy (paths point to this repository). Analyses A (specificity), B (confirmatory replication) and C (seed-then-pairing rule), as fixed in PROTOCOL.md."""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "frozen") + "/"
OUT = os.environ.get("REVISION_OUT", os.path.join(HERE, "..", "results"))
SEED = 26120301; B = 10000
hp = pd.concat([pd.read_csv(F + f) for f in ["HALL2025_REDUCED_PANEL_REPLAY_R1/04_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv",
     "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/06_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv", "TargetScanCNN/task3_hall_pair_results.csv"]])
hp["model"] = hp.model.replace({"miRBenchCNN_Manakov": "Manakov"})
h = pd.read_csv(os.path.join(HERE, "hall_site_features.csv")).set_index(["miRNA", "hall_site_id"])
base = hp[hp.model == "RNAduplex"][["pair_id", "miRNA", "pair_family", "site_A", "site_B", "DeltaE", "experimental_direction", "determinate"]].set_index("pair_id")
ka = list(zip(base.miRNA, base.site_A)); kb = list(zip(base.miRNA, base.site_B))
for col in ["C", "P_wc", "P_wcgu"]:
    base[col + "_A"] = h[col].reindex(ka).values; base[col + "_B"] = h[col].reindex(kb).values
base["dP_wc"] = base.P_wc_B - base.P_wc_A; base["dP_wcgu"] = base.P_wcgu_B - base.P_wcgu_A
base["dSPR"] = 100 * (base.C_B - base.C_A) + base.dP_wc
base["sameC"] = base.C_A == base.C_B
MODELS = ["RNAduplex", "RNAhybrid", "miRanda", "miRBind2", "Manakov", "Mimosa", "TargetScanCNN"]
dS = hp.pivot(index="pair_id", columns="model", values="DeltaS").loc[base.index]
corr = hp.pivot(index="pair_id", columns="model", values="direction_correct").loc[base.index]
for r in ["dP_wc", "dP_wcgu", "dSPR"]:  # reference calls: ties half credit
    s = np.sign(base[r]); corr[r] = np.where(s == 0, 0.5, (s == base.experimental_direction).astype(float)); dS[r] = base[r]
sites = pd.Index(pd.unique(pd.concat([base.site_A + "@" + base.miRNA, base.site_B + "@" + base.miRNA])))
ia = sites.get_indexer(base.site_A + "@" + base.miRNA); ib = sites.get_indexer(base.site_B + "@" + base.miRNA); S = len(sites)
rng = np.random.default_rng(SEED); W = np.empty((B, len(base)))
for i in range(B):
    w = np.bincount(rng.integers(0, S, S), minlength=S); W[i] = w[ia] * w[ib]
rows = []
def add(k, v, n, lo=np.nan, hi=np.nan, note=""): rows.append(dict(key=k, value=v, n=n, ci_low=lo, ci_high=hi, note=note))

# ---- A. specificity: AUC of |dS| effect (determinate) vs null (indeterminate)
def wauc(x, y, w):
    """weighted AUC: P(|dS| effect > |dS| null), ties 1/2; x score, y 1/0 label, w weights"""
    o = np.argsort(x, kind="mergesort"); x, y, w = x[o], y[o], w[o]
    ux, inv = np.unique(x, return_inverse=True)
    wp = np.bincount(inv, weights=w * y, minlength=len(ux)); wn = np.bincount(inv, weights=w * (1 - y), minlength=len(ux))
    cn = np.cumsum(wn) - wn
    return ((wp * (cn + 0.5 * wn)).sum()) / (wp.sum() * wn.sum())
lab = base.determinate.astype(bool).values.astype(float)
fams = {"overall": np.ones(len(base), bool), "seed": (base.pair_family == "SEED_CHANGE").values,
        "3p": (base.pair_family == "THREE_PRIME_PAIRING_CHANGE").values, "offset": (base.pair_family == "OFFSET_CHANGE").values}
for name in MODELS + ["dP_wc", "dSPR"]:
    x = dS[name].abs().values
    for f, m in fams.items():
        ok = m & np.isfinite(x)
        bs = np.array([wauc(x[ok], lab[ok], W[i, ok]) for i in range(B)])
        add(f"spec.auc.{f}.{name}", wauc(x[ok], lab[ok], np.ones(ok.sum())), int(ok.sum()), *np.nanquantile(bs, [.025, .975]),
            "AUC of |dS|, determinate vs indeterminate pairs; site-node bootstrap B=10000 seed 26120301")

# ---- B and C: balanced accuracy on determinate pairs
det = base.determinate.astype(bool).values; ed = base.experimental_direction.values
def wba(c, w, m):
    r = []
    for d in (-1, 1):
        mm = m & (ed == d) & np.isfinite(c)
        r.append((w[..., mm] * c[mm]).sum(-1) / w[..., mm].sum(-1))
    return np.mean(r, axis=0)
strata = {"sameC": det & base.sameC.values, "sameC.seed": det & base.sameC.values & fams["seed"],
          "sameC.3p": det & base.sameC.values & fams["3p"], "sameC.offset": det & base.sameC.values & fams["offset"],
          "seed": det & fams["seed"], "3p": det & fams["3p"], "offset": det & fams["offset"], "overall": det}
cv = {k: corr[k].values.astype(float) for k in corr.columns}
one = np.ones(len(base))
for s, m in strata.items():
    for name in MODELS + ["dP_wc", "dP_wcgu", "dSPR"]:
        bs = wba(cv[name], W, m); add(f"hall.ba.{s}.{name}", wba(cv[name], one, m), int(m.sum()), *np.quantile(bs, [.025, .975]), "site-node bootstrap")
def contrast(key, a, b, m, note=""):
    va = np.mean([wba(cv[x], one, m) for x in a]); vb = np.mean([wba(cv[x], one, m) for x in b])
    da = np.mean([wba(cv[x], W, m) for x in a], axis=0) - np.mean([wba(cv[x], W, m) for x in b], axis=0)
    add(key, va - vb, int(m.sum()), *np.quantile(da, [.025, .975]), note)
C3 = ["RNAduplex", "RNAhybrid", "miRanda"]; L = ["Manakov", "miRBind2"]
for s in ["sameC", "sameC.seed", "sameC.3p", "sameC.offset"]:
    m = strata[s]
    contrast(f"hall.contrast.{s}.pairref_wc_minus_learned", ["dP_wc"], L, m, "PRIMARY" if s == "sameC" else "secondary")
    contrast(f"hall.contrast.{s}.pairref_wcgu_minus_learned", ["dP_wcgu"], L, m, "secondary")
    contrast(f"hall.contrast.{s}.classic_minus_pairref_wc", C3, ["dP_wc"], m, "secondary")
    for x in L + ["Mimosa", "TargetScanCNN"]: contrast(f"hall.contrast.{s}.pairref_wc_minus_{x}", ["dP_wc"], [x], m, "secondary")
for s in ["seed", "3p", "offset", "overall"]:
    m = strata[s]
    for x in MODELS: contrast(f"hall.contrast.{s}.SPR_minus_{x}", ["dSPR"], [x], m, "SPR vs predictor")
os.makedirs(OUT, exist_ok=True); pd.DataFrame(rows).to_csv(os.path.join(OUT, "REVISION_HALL_RESULTS.csv"), index=False)
print("hall done", len(rows))
