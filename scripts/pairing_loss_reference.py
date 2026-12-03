#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Post hoc pairing-loss reference for miRVerified (Task 1) and its paired contrasts with the predictors.

Defined after the predictor results were known (added in revision, v1.0.1); reported in the paper as a
secondary reference, not as a pre-specified endpoint. The reference calls WT stronger when P(WT) > P(MUT),
MUT stronger when P(WT) < P(MUT) and a tie otherwise, where P is the complementarity count computed by
scoring/pairing_loss_reference/compute_pairing_counts.py. Scored like the predictors (1 / 0.5 / 0).

Reads frozen/ only. Writes results/PAIRING_LOSS_REFERENCE.csv and results/PAIRING_LOSS_CONTRASTS.csv and
compares them with expected/. Exit 1 on any difference.
  Reference CIs: PMID-cluster bootstrap, B = 10,000, seed 26093003 (as for the predictors).
  Contrasts:     paired PMID-cluster bootstrap on common support, B = 10,000, seed 26112201.
"""
import os, sys
import numpy as np, pandas as pd

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = os.path.join(H, "frozen"); R3 = os.path.join(F, "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3", "data")
SRC = {"RNAduplex": os.path.join(R3, "record_level_wt_mut_pairs_rnaduplex_r2.csv"),
       "RNAhybrid": os.path.join(R3, "record_level_wt_mut_pairs_rnahybrid_r2.csv"),
       "miRanda": os.path.join(R3, "record_level_wt_mut_pairs_miranda.csv"),
       "miRBind2": os.path.join(R3, "record_level_wt_mut_pairs_mirbind2.csv"),
       "Manakov": os.path.join(F, "MANAKOV_R3_REPLAY_R1", "manakov_r3_pair_scores.csv"),
       "Mimosa": os.path.join(F, "MIRVERIFIED_NEURAL_REPLAY_R1", "mimosa_r3_pair_scores.csv"),
       "TargetScanCNN": os.path.join(F, "TargetScanCNN", "task1_pair_scores.csv")}

tax = pd.read_csv(os.path.join(F, "MIRVERIFIED_R3_CONSTRUCT_VALIDITY_AUDIT_R1", "r3_taxonomy_mapping.csv")).set_index("pair_id")
cnt = pd.read_csv(os.path.join(F, "pairing_loss_reference", "pairing_counts.csv"), index_col=0)
rec = pd.DataFrame(index=tax.index); rec["group"] = tax.taxonomy_group_final
rec["pmid"] = pd.read_csv(SRC["miRBind2"]).set_index("record_id").pmid.loc[rec.index]
for name in ("wc", "wcgu"):
    d = cnt.loc[rec.index, f"P_wt_{name}"] - cnt.loc[rec.index, f"P_mut_{name}"]
    rec[name] = np.where(d > 0, 1.0, np.where(d < 0, 0.0, 0.5))
for k, f in SRC.items():
    x = pd.read_csv(f)
    if "record_id" in x.columns: x = x.set_index("record_id"); d = x.delta.where(x.status == "SUCCESS")
    else: x = x.set_index("pair_id"); d = x.score_delta
    rec[k] = pd.Series(np.where(d.isna(), np.nan, np.where(d > 0, 1.0, np.where(d < 0, 0.0, 0.5))), index=d.index).loc[rec.index]

cl = pd.factorize(rec.pmid)[0]; K = cl.max() + 1
strata = {"overall": np.ones(len(rec), bool), "canon": rec.group.eq("CANONICAL_EASY").values,
          "noncanon": rec.group.eq("NONCANONICAL_HARD").values}
# sanity: the record files reproduce the frozen noncanonical concordances reported in the paper
for k, v in {"RNAduplex": 0.920330, "miRanda": 0.950549, "Manakov": 0.785714, "TargetScanCNN": 0.785714}.items():
    assert abs(rec.loc[strata["noncanon"], k].mean() - v) < 1e-5, k


def cluster_ci(mask, col, B=10000, seed=26093003):
    v = rec[col].values
    s = np.bincount(cl[mask], weights=v[mask], minlength=K); n = np.bincount(cl[mask], minlength=K)
    r = np.random.default_rng(seed); bs = np.empty(B)
    for i in range(B):
        w = np.bincount(r.integers(0, K, K), minlength=K); bs[i] = (w * s).sum() / max((w * n).sum(), 1)
    return v[mask].mean(), int(mask.sum()), np.quantile(bs, [0.025, 0.975])


def paired_diff(a, b, mask, B=10000, seed=26112201):
    ok = mask & rec[a + b].notna().all(axis=1).values
    va = rec.loc[ok, a].mean(axis=1).values; vb = rec.loc[ok, b].mean(axis=1).values; c = cl[ok]
    sa = np.bincount(c, weights=va, minlength=K); sb = np.bincount(c, weights=vb, minlength=K); n = np.bincount(c, minlength=K)
    r = np.random.default_rng(seed); bs = np.empty(B)
    for i in range(B):
        w = np.bincount(r.integers(0, K, K), minlength=K); bs[i] = ((w * sa).sum() - (w * sb).sum()) / max((w * n).sum(), 1)
    return va.mean() - vb.mean(), int(ok.sum()), *np.quantile(bs, [0.025, 0.975])


ref = []
for name in ("wc", "wcgu"):
    for s, mask in strata.items():
        e, n, c = cluster_ci(mask, name); v = rec.loc[mask, name]
        ref.append(dict(key=f"mv.pairref_{name}.{s}", value=e, n=n, ci_low=c[0], ci_high=c[1],
                        n_wt=int((v == 1).sum()), n_tie=int((v == 0.5).sum()), n_mut=int((v == 0).sum())))
C = ["RNAduplex", "RNAhybrid", "miRanda"]; L = ["Manakov", "miRBind2"]; nc = strata["noncanon"]
con = []
for name, a, b in [("classic_minus_pairref_wc", C, ["wc"]), ("pairref_wc_minus_learned", ["wc"], L),
                   ("pairref_wc_minus_TargetScanCNN", ["wc"], ["TargetScanCNN"]),
                   ("classic_minus_pairref_wcgu", C, ["wcgu"]), ("pairref_wcgu_minus_learned", ["wcgu"], L),
                   ("pairref_wcgu_minus_TargetScanCNN", ["wcgu"], ["TargetScanCNN"])] + \
                  [(f"{m}_minus_pairref_wc", [m], ["wc"]) for m in C + L + ["Mimosa", "TargetScanCNN"]]:
    e, n, lo, hi = paired_diff(a, b, nc); con.append(dict(key=f"mv.contrast.noncanon.{name}", value=e, n=n, ci_low=lo, ci_high=hi))

os.makedirs(os.path.join(H, "results"), exist_ok=True)
ok = True
for fn, rows in [("PAIRING_LOSS_REFERENCE.csv", ref), ("PAIRING_LOSS_CONTRASTS.csv", con)]:
    got = pd.DataFrame(rows); got.to_csv(os.path.join(H, "results", fn), index=False)
    exp = pd.read_csv(os.path.join(H, "expected", fn))
    m = len(exp) == len(got) and (exp.key.values == got.key.values).all() and all(
        np.allclose(exp[c].astype(float), got[c].astype(float), rtol=0, atol=1e-9) for c in ("value", "n", "ci_low", "ci_high"))
    print(f"{fn}: {len(got)} rows; " + ("match expected/" if m else "MISMATCH")); ok &= bool(m)
sys.exit(0 if ok else 1)
