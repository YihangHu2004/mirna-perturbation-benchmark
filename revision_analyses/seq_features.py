#!/usr/bin/env python3
"""Sequence features (no outcomes): canonical seed-match class and complementarity counts for Hall sites and miRVerified records."""
import os, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(os.path.dirname(HERE), "..", "05_公开发布包", "mirna-perturbation-benchmark")
COH = os.path.expanduser("~/Desktop/mirna/miRNA_project_transfer_2026-09-14/MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/input/cohort_1895.csv")
WC = {("A","U"),("U","A"),("G","C"),("C","G")}; GU = WC | {("G","U"),("U","G")}
RC = str.maketrans("ACGU", "UGCA")
def norm(s): return s.upper().replace("T", "U")
def rc(s): return s.translate(RC)[::-1]
def pairs(m, x, allowed):
    m = norm(m); t = norm(x)[::-1]; best = 0
    for off in range(-len(t)+1, len(m)):
        best = max(best, sum(1 for i in range(len(m)) if 0 <= i-off < len(t) and (m[i], t[i-off]) in allowed))
    return best
def seed_class(m, x):
    """4 = 8mer, 3 = 7mer-m8, 2 = 7mer-A1, 1 = 6mer, 0 = none (Watson-Crick, TargetScan definitions)."""
    m = norm(m); x = norm(x); s7 = rc(m[1:8]); s6 = rc(m[1:7])
    if s7 + "A" in x: return 4
    if s7 in x: return 3
    if s6 + "A" in x: return 2
    if s6 in x: return 1
    return 0
if __name__ == "__main__":
    r = pd.read_csv(os.path.join(PKG, "data/hall/HALL_COGNATE_SEQUENCE_INPUT_REGISTRY.csv"))
    r["C"] = [seed_class(m, x) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
    r["P_wc"] = [pairs(m, x, WC) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
    r["P_wcgu"] = [pairs(m, x, GU) for m, x in zip(r.miRNA_sequence, r.target_site_sequence)]
    h = r.groupby(["miRNA", "hall_site_id"]).agg(site_class=("site_class","first"), C=("C","mean"), C_min=("C","min"), C_max=("C","max"),
                                                 P_wc=("P_wc","mean"), P_wcgu=("P_wcgu","mean"), n_ctx=("C","size")).reset_index()
    h.to_csv(os.path.join(HERE, "hall_site_features.csv"), index=False)
    c = pd.read_csv(COH).set_index("record_id")
    f = pd.DataFrame(index=c.index); f.index.name = "pair_id"
    for a, col in [("wt", "wt_sequence"), ("mut", "mut_sequence")]:
        f[f"C_{a}"] = [seed_class(m, x) for m, x in zip(c.mirna_sequence, c[col])]
    f.to_csv(os.path.join(HERE, "mv_seed_class.csv"))
    print(h.groupby("site_class")[["C","C_min","C_max"]].describe().T.to_string()[:1500])
