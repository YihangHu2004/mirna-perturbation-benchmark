#!/usr/bin/env python3
"""Release copy (paths point to this repository). Analysis C on Task 1 (miRVerified): seed-then-pairing rule (not independent: pairing defined post hoc on Task 1)."""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "frozen")
OUT = os.environ.get("REVISION_OUT", os.path.join(HERE, "..", "results"))
tax = pd.read_csv(os.path.join(F, "MIRVERIFIED_R3_CONSTRUCT_VALIDITY_AUDIT_R1", "r3_taxonomy_mapping.csv")).set_index("pair_id")
rec = pd.read_csv(os.path.join(F, "pairing_loss_reference", "pairing_counts.csv"), index_col=0).loc[tax.index]
rec["group"] = tax.taxonomy_group_final
rec["pmid"] = pd.read_csv(os.path.join(F, "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3", "data", "record_level_wt_mut_pairs_mirbind2.csv")).set_index("record_id").pmid.loc[rec.index]
c = pd.read_csv(os.path.join(HERE, "mv_seed_class.csv"), index_col=0).loc[rec.index]
d = 100 * (c.C_wt - c.C_mut) + (rec.P_wt_wc - rec.P_mut_wc)
rec["spr"] = np.where(d > 0, 1.0, np.where(d < 0, 0.0, 0.5))
cl = pd.factorize(rec.pmid)[0]; K = cl.max() + 1
rows = []
for s, m in {"overall": np.ones(len(rec), bool), "canon": rec.group.eq("CANONICAL_EASY").values, "noncanon": rec.group.eq("NONCANONICAL_HARD").values}.items():
    v = rec.spr.values; sm = np.bincount(cl[m], weights=v[m], minlength=K); n = np.bincount(cl[m], minlength=K)
    r = np.random.default_rng(26093003); bs = np.empty(10000)
    for i in range(10000):
        w = np.bincount(r.integers(0, K, K), minlength=K); bs[i] = (w * sm).sum() / (w * n).sum()
    lo, hi = np.quantile(bs, [.025, .975]); x = rec.spr[m]
    rows.append(dict(key=f"mv.spr.{s}", value=v[m].mean(), n=int(m.sum()), ci_low=lo, ci_high=hi, n_wt=int((x == 1).sum()), n_tie=int((x == .5).sum()), n_mut=int((x == 0).sum())))
out = pd.DataFrame(rows); os.makedirs(OUT, exist_ok=True); out.to_csv(os.path.join(OUT, "REVISION_TASK1_SPR.csv"), index=False); print(out.round(3).to_string(index=False))
print("seed-class change in noncanonical:", int(((c.C_wt != c.C_mut) & rec.group.eq("NONCANONICAL_HARD")).sum()))
