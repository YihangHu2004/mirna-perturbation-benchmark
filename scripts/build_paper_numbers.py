#!/usr/bin/env python3
"""Build PAPER_NUMBERS_V3.csv: the single source of every number quoted in MANUSCRIPT_V3.

Read-only on the original project. Every row records the source file path and its SHA-256.
Usage:  python3 scripts/build_paper_numbers.py   (reads frozen/, writes results/PAPER_NUMBERS.csv)
"""
import argparse, hashlib, itertools, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "frozen"))
ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "PAPER_NUMBERS.csv"))
a = ap.parse_args()
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
R = a.root.rstrip("/") + "/"

SRC = {
    "mv_main": "MIRVERIFIED_SIX_MODEL_FINAL_R2/six_model_main_results.csv",
    "mv_strata": "PAPER_SYNTHESIS_R2/figure2_r2_final_audit/FIG2_R2_STRATIFIED_CONTRAST.csv",
    "alt": "MIRVERIFIED_V4_R4_FULL_REPLAY_20261008/independent_r4_protocol/completion_r3_hardcase_alt/ALT_MATCHED_CONTROL_RESULTS.csv",
    "snv": "MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/snv_final/FINAL_SIX_MODEL_SNV_CURRENT.csv",
    "dnv_scores": "MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/03_dnv_scores/frozen/DNV_SCORE_LONG_FROZEN.csv",
    "dnv_reg": "MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv",
    "e2_all": "MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/04_statistics/common_estimand/COMMON_E2_CURRENT.csv",
    "strict": "MIRNA_MISFIT_SHORTCUT_AUDIT_R1/08_results/FINAL_SHORTCUT_AUDIT_SUMMARY_R4.csv",
    "features": "MIRNA_MISFIT_SHORTCUT_AUDIT_R1/02_features/DNV_SIMPLE_FEATURES.csv",
    "hall": "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/08_cross_model/HALL_EXTENDED_PANEL_SUMMARY.csv",
    # stage 2 (baselines)
    "mv_tax": "MIRVERIFIED_R3_CONSTRUCT_VALIDITY_AUDIT_R1/r3_taxonomy_mapping.csv",
    "snv_raw": "MIRNA_MISFIT_BIOLOGICAL_CALIBRATION_GATE0_R1/data/processed/MISFIT_SNV_69_RAW.csv",
    "ridge_oof": "MIRNA_MISFIT_SHORTCUT_AUDIT_R1/03_simple_baselines/DNV_SIMPLE_BASELINE_OOF.csv",
    "hall_pairs_classic": "HALL2025_REDUCED_PANEL_REPLAY_R1/04_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv",
    "hall_pairs_neural": "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/06_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv",
    # stage 3 (record-level R3 outcomes; each validated against the frozen WT/TIE/MUT/failure counts below)
    "r3_RNAduplex": "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/data/record_level_wt_mut_pairs_rnaduplex_r2.csv",
    "r3_RNAhybrid": "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/data/record_level_wt_mut_pairs_rnahybrid_r2.csv",  # NOT the non-r2 file: it is all ties
    "r3_miRanda": "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/data/record_level_wt_mut_pairs_miranda.csv",
    "r3_miRBind2": "MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/data/record_level_wt_mut_pairs_mirbind2.csv",
    "r3_miRBenchCNN_Manakov": "MANAKOV_R3_REPLAY_R1/manakov_r3_pair_scores.csv",
    "r3_Mimosa": "MIRVERIFIED_NEURAL_REPLAY_R1/mimosa_r3_pair_scores.csv",
    # seventh model (TargetScanCNN, official miRBench all-window path; scored 2026-11-22; absolute paths outside the frozen root)
    "r3_TargetScanCNN": "TargetScanCNN/task1_pair_scores.csv",
    "dnv_tscnn": "TargetScanCNN/task2_variant_scores.csv",
    "hall_pairs_tscnn": "TargetScanCNN/task3_hall_pair_results.csv",
}
_P = lambda p: p if os.path.isabs(p) else R + p
# fall back: locate files whose expected path moved
for k, p in list(SRC.items()):
    if not os.path.exists(_P(p)):
        base = os.path.basename(p); hit = None
        for dp, dn, fn in os.walk(R + p.split("/")[0]):
            if "site-packages" in dp: continue
            if base in fn: hit = os.path.join(dp, base); break
        if hit is None: sys.exit(f"missing source {k}: {p}")
        SRC[k] = os.path.relpath(hit, R)

def sha(p):
    h = hashlib.sha256()
    with open(_P(p), "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()
SHA = {k: sha(p) for k, p in SRC.items()}
rows = []
def add(key, value, src, n=None, lo=None, hi=None, note=""):
    rows.append(dict(key=key, value=value, n=n, ci_low=lo, ci_high=hi, source=SRC[src], source_sha256=SHA[src], note=note))
rd = lambda k: pd.read_csv(_P(SRC[k]))
NEURAL = ("miRBind2", "Mimosa", "miRBenchCNN_Manakov")
def hsrc(mdl): return "hall_pairs_tscnn" if mdl == "TargetScanCNN" else ("hall_pairs_neural" if mdl in NEURAL else "hall_pairs_classic")

# ---------- miRVerified R3 (Figure 2) ----------
m = rd("mv_main")
for _, r in m.iterrows():
    nan = r.N_primary - r.failure_count
    add(f"mv.overall.{r.model}", r.directional_fidelity, "mv_main", nan, r.ci_lower, r.ci_upper,
        f"(WT+0.5*TIE)/N_analyzable; N_primary={r.N_primary}; failures={r.failure_count}; PMID-cluster bootstrap B=10000 seed 26093003")
    for c in ["WT_count", "TIE_count", "MUT_count", "failure_count"]:
        add(f"mv.count.{r.model}.{c}", r[c], "mv_main")
s = rd("mv_strata")
for _, r in s.iterrows():
    add(f"mv.easy.{r.model}", r.easy_fidelity, "mv_strata", r.easy_n_analyzable, r.easy_ci_lower_wilson, r.easy_ci_upper_wilson, "CANONICAL_EASY; Wilson 95% CI")
    add(f"mv.hard.{r.model}", r.hard_fidelity, "mv_strata", r.hard_n_analyzable, r.hard_ci_lower_wilson, r.hard_ci_upper_wilson, "NONCANONICAL_HARD; Wilson 95% CI")
    add(f"mv.easy_minus_hard.{r.model}", r.descriptive_easy_minus_hard, "mv_strata", note="descriptive; no contrast CI available")

alt = rd("alt")
for mdl, g in alt.groupby("model"):
    add(f"alt.qalt.{mdl}", g.observed_delta_rank_fraction.mean(), "alt", g.parent_id.nunique(),
        note=f"MVR4 cohort; {int(g.n_alt.sum())} synthetic ALT; parent-level mean rank fraction; no phenotype for ALT")

# ---------- miSFIT (Figure 3) ----------
snv = rd("snv")
for _, r in snv.iterrows():
    lo = hi = None
    if isinstance(r.CI, str) and "," in r.CI: lo, hi = map(float, r.CI.split(","))
    add(f"misfit.snv_rho.{r.model}", r.rho, "snv", 69, lo, hi, "Spearman(WT_oriented - variant_oriented, Y); n=69")

_ts = rd("dnv_tscnn").set_index("variant_id"); _sr = pd.read_csv(_P(SRC["snv_raw"]))
_snv_ids = list(_sr.variant_id)
_dS = _ts.loc["WT", "oriented_score"] - _ts.loc[_snv_ids, "oriented_score"].values
add("misfit.snv_rho.TargetScanCNN", spearmanr(_dS, _sr.reported_mean).correlation, "dnv_tscnn", 69, note="Spearman(WT_oriented - variant_oriented, Y); n=69; computed 2026-11-22; no interval")
sc = pd.concat([rd("dnv_scores"), rd("dnv_tscnn")[lambda x: x.variant_id.str.contains("__")]], ignore_index=True); reg = rd("dnv_reg"); ft = rd("features").set_index("variant_id")
M = sc.pivot(index="variant_id", columns="model", values="oriented_score")
d = reg.set_index("variant_id")[["position_pair_id", "position_1", "position_2", "Y_mean"]].join(M)
# G.U wobble status of each substitution, derived from sequence. Target position p pairs with miR-17 position 24 - p
# (antiparallel; the target is the exact reverse complement of miR-17). The frozen feature table used the WRONG
# (parallel) mapping, miRNA position p; that is asserted below and kept only as "_old" for the record.
MIR17_RNA = "CAAAGUGCUUACAGUGCAGGUAG"; WT_SITE = "CTACCTGCACTGTAAGCACTTTG"
_cmp = {"A": "U", "C": "G", "G": "C", "U": "A"}
assert all(_cmp[MIR17_RNA[24 - q - 1]] == WT_SITE[q - 1].replace("T", "U") for q in range(1, 24))
def _gu(pos, alt, mirpos):
    t = alt.replace("T", "U"); mb = MIR17_RNA[mirpos - 1]
    return int((t == "G" and mb == "U") or (t == "U" and mb == "G"))
_r = reg.set_index("variant_id").loc[d.index]
d["GUi"] = [_gu(q, a, 24 - q) for q, a in zip(_r.position_1, _r.alt_base_1)]
d["GUj"] = [_gu(q, a, 24 - q) for q, a in zip(_r.position_2, _r.alt_base_2)]
d["GUi_old"] = [ft.loc[x, f"GU_at_pos_{int(q)}"] for x, q in zip(d.index, d.position_1)]
d["GUj_old"] = [ft.loc[x, f"GU_at_pos_{int(q)}"] for x, q in zip(d.index, d.position_2)]
assert all(int(o) == _gu(q, a, q) for o, q, a in zip(d.GUi_old, _r.position_1, _r.alt_base_1)), "old GU is not the parallel mapping"
assert all(int(o) == _gu(q, a, q) for o, q, a in zip(d.GUj_old, _r.position_2, _r.alt_base_2)), "old GU is not the parallel mapping"
d["dGC"] = ft.loc[d.index, "delta_GC_vs_WT"]
models = list(M.columns)
def pairs(key):
    out = []
    for _, g in d.groupby(key): out += list(itertools.combinations(g.index, 2))
    return np.array(out)
P_all, P_strict = pairs("position_pair_id"), pairs(["position_pair_id", "GUi", "GUj", "dGC"])
P_strict_old = pairs(["position_pair_id", "GUi_old", "GUj_old", "dGC"])  # frozen (mis-annotated) strata, validation only
_p1 = d.loc[P_strict[:, 0], "position_1"].values - 1; _p2 = d.loc[P_strict[:, 0], "position_2"].values - 1
_rng = np.random.default_rng(26100301)
NODE_W = [np.bincount(_rng.integers(0, 23, 23), minlength=23) for _ in range(10000)]  # 23-position node bootstrap (frozen scheme)
def node_ci(svec):
    """CI of the mean of comparison scores; comparison weight = w[pos_i] * w[pos_j]."""
    bs = []
    for w in NODE_W:
        ww = w[_p1] * w[_p2]
        if ww.sum() > 0: bs.append((ww * svec).sum() / ww.sum())
    return np.quantile(bs, [0.025, 0.975])
def svec_model(col, P):
    ds = d.loc[P[:, 0], col].values - d.loc[P[:, 1], col].values; dy = d.loc[P[:, 0], "Y_mean"].values - d.loc[P[:, 1], "Y_mean"].values
    x = -np.sign(ds) * np.sign(dy); return np.where(x > 0, 1.0, np.where(x == 0, 0.5, 0.0))
def conc(col, P):
    ds = d.loc[P[:, 0], col].values - d.loc[P[:, 1], col].values
    dy = d.loc[P[:, 0], "Y_mean"].values - d.loc[P[:, 1], "Y_mean"].values
    s = -np.sign(ds) * np.sign(dy)  # higher oriented score => stronger repression => lower Y
    return ((s > 0).sum() + 0.5 * (s == 0).sum()) / len(s), float((ds == 0).mean())
e2 = rd("e2_all").set_index("model"); st = rd("strict").set_index("model")
for mdl in models:
    rho_pert = spearmanr(-d[mdl], d.Y_mean).correlation  # D = S_WT - S_var; S_WT constant
    add(f"misfit.dnv_rho.{mdl}", rho_pert, "dnv_scores", len(d), note="Spearman(WT_oriented - variant_oriented, Y); equals -rho(variant_oriented, Y)")
    pm = d.groupby("position_pair_id")[[mdl, "Y_mean"]].mean()
    add(f"misfit.dnv_between_pair_rho.{mdl}", spearmanr(-pm[mdl], pm.Y_mean).correlation, "dnv_scores", 253, note="position-pair means, perturbation orientation")
    v, t = conc(mdl, P_all)
    if mdl in e2.index:
        assert abs(v - e2.loc[mdl, "observed_common"]) < 1e-9, f"E2-all mismatch {mdl}"
        add(f"misfit.e2_all.{mdl}", v, "e2_all", len(P_all), note=f"all within-pair comparisons (253x36); tie fraction {t:.4f}; Holm p={e2.loc[mdl,'Holm_p_common']:.2g}")
        v_old, _ = conc(mdl, P_strict_old)
        assert abs(v_old - st.loc[mdl, "strict_M2_E2"]) < 1e-9, f"frozen strict M2 not reproduced {mdl}"
        add(f"misfit.e2_strict_oldGU.{mdl}", v_old, "strict", len(P_strict_old), st.loc[mdl, "strict_M2_CI_low"], st.loc[mdl, "strict_M2_CI_high"],
            "SUPERSEDED: frozen strict M2 built on mis-oriented G.U annotation; record only")
    else:  # seventh model: no frozen value to reproduce
        add(f"misfit.e2_all.{mdl}", v, "dnv_tscnn", len(P_all), note=f"all within-pair comparisons (253x36); tie fraction {t:.4f}; computed 2026-11-22")
    v, t = conc(mdl, P_strict); lo_, hi_ = node_ci(svec_model(mdl, P_strict))
    add(f"misfit.e2_strict.{mdl}", v, "dnv_scores", len(P_strict), lo_, hi_,
        f"strict-M2 with sequence-derived G.U status; tie fraction {t:.4f}; 23-position node bootstrap B=10000 seed 26100301")
add("misfit.snv_informed_strict_m2_oldGU", float(st.SNV_informed_M2.iloc[0]), "strict", len(P_strict_old), note="SUPERSEDED (old strata)")
add("misfit.n_strict_comparisons", len(P_strict), "strict"); add("misfit.n_all_within_pair", len(P_all), "e2_all")
add("misfit.n_strata_contributing", int((d.groupby(["position_pair_id", "GUi", "GUj", "dGC"]).size() >= 2).sum()), "dnv_scores")
add("misfit.n_gu_mismatch_variants", int(((d.GUi != d.GUi_old) | (d.GUj != d.GUj_old)).sum()), "features", len(d),
    note="variants whose frozen G.U annotation differs from the sequence-derived status")

# ---------- Hall (Figure 4) ----------
h = rd("hall")
for _, r in h.iterrows():
    add(f"hall.overall.{r.model}", r.overall_accuracy, "hall", r.overall_n_determinate, r.overall_CI_low, r.overall_CI_high, "site-node bootstrap B=10000 seed 26100401")
    for ax, pre in [("seed", "seed"), ("3p", "three_prime"), ("offset", "offset")]:
        add(f"hall.{ax}.{r.model}", r[f"{pre}_accuracy"], "hall", r[f"{pre}_n_determinate"], r[f"{pre}_CI_low"], r[f"{pre}_CI_high"], "site-node bootstrap")

# =====================================================================
# STAGE 2: simple-rule baselines and references
# =====================================================================
# --- miRVerified seed rule: predict WT stronger when the frozen sequence annotation says the
# WT canonical seed match is destroyed or weakened by the mutation; abstain (tie, half credit) otherwise.
tax = rd("mv_tax")
covered = tax.seed_transition.isin(["SEED_DESTROYED", "SEED_WEAKENED"])
refs_wt = 1.0  # every R3 reference is WT-favorable (R7_BASELINE_VS_MODEL_FINAL baseline_wt_fraction = 1.0)
add("mv.seedrule.coverage_n", int(covered.sum()), "mv_tax", len(tax), note="SEED_DESTROYED + SEED_WEAKENED")
add("mv.seedrule.coverage_frac", covered.mean(), "mv_tax", len(tax))
add("mv.seedrule.overall", (covered.sum() * refs_wt + 0.5 * (~covered).sum()) / len(tax), "mv_tax", len(tax),
    note="rule correct on covered records (all refs WT-favorable); abstentions scored as ties (0.5)")
add("mv.seedrule.easy", ((tax.taxonomy_group_final == "CANONICAL_EASY") & covered).sum() / (tax.taxonomy_group_final == "CANONICAL_EASY").sum(), "mv_tax")
add("mv.seedrule.hard", 0.5, "mv_tax", int((tax.taxonomy_group_final == "NONCANONICAL_HARD").sum()), note="rule abstains on every noncanonical WT site")
add("mv.n_seed_destroyed", int((tax.seed_transition == "SEED_DESTROYED").sum()), "mv_tax")

# --- miSFIT references (predict Y directly: higher prediction = higher abundance)
snvraw = rd("snv_raw"); Ys = {(r.position, r.ALT_base): r.reported_mean for r in snvraw.itertuples()}
d["snv_add"] = [Ys[(p1, a1)] + Ys[(p2, a2)] for p1, a1, p2, a2 in zip(reg.set_index("variant_id").loc[d.index, "position_1"],
                reg.set_index("variant_id").loc[d.index, "alt_base_1"], reg.set_index("variant_id").loc[d.index, "position_2"],
                reg.set_index("variant_id").loc[d.index, "alt_base_2"])]
# sequence heuristic, refitted with the corrected G.U features: ridge on mutated-position one-hot (23), G.U indicator per
# mutated position (23) and delta-GC; grouped 5-fold OOF using the frozen fold assignment (folds are position-pair groups)
from sklearn.linear_model import Ridge
_oof = rd("ridge_oof").set_index("variant_id").loc[d.index]
d["ridge_oldGU"] = _oof.simple_pred_oof
_X = np.zeros((len(d), 47))
for i_, (q1, q2, g1, g2, dg) in enumerate(zip(d.position_1, d.position_2, d.GUi, d.GUj, d.dGC)):
    _X[i_, q1 - 1] = 1; _X[i_, q2 - 1] = 1; _X[i_, 23 + q1 - 1] = g1; _X[i_, 23 + q2 - 1] = g2; _X[i_, 46] = dg
_pred = np.zeros(len(d))
for f_ in sorted(_oof.fold.unique()):
    tr = (_oof.fold != f_).values; te = ~tr
    _pred[te] = Ridge(alpha=1.0).fit(_X[tr], d.Y_mean.values[tr]).predict(_X[te])
d["ridge"] = _pred
d["rep1"] = reg.set_index("variant_id").loc[d.index, "Y_rep1"]
d["rep23"] = reg.set_index("variant_id").loc[d.index, ["Y_rep2", "Y_rep3"]].mean(axis=1)
def conc_y(col, P, target="Y_mean"):
    ds = d.loc[P[:, 0], col].values - d.loc[P[:, 1], col].values
    dy = d.loc[P[:, 0], target].values - d.loc[P[:, 1], target].values
    s = np.sign(ds) * np.sign(dy)
    return ((s > 0).sum() + 0.5 * (s == 0).sum()) / len(s), float((ds == 0).mean())
for col, src, lab in [("snv_add", "snv_raw", "SNV-additive reference: Y_snv(i,a)+Y_snv(j,b), measured SNV data"),
                      ("ridge", "ridge_oof", "sequence heuristic: grouped 5-fold OOF ridge on position one-hot, G.U, mismatch, GC features")]:
    k = "snvadd" if col == "snv_add" else "ridge"
    add(f"misfit.{k}.dnv_rho", spearmanr(d[col], d.Y_mean).correlation, src, len(d), note=lab)
    v, t = conc_y(col, P_all); add(f"misfit.{k}.e2_all", v, src, len(P_all), note=f"tie fraction {t:.4f}")
    v, t = conc_y(col, P_strict); add(f"misfit.{k}.e2_strict", v, src, len(P_strict), note=f"tie fraction {t:.4f}")
assert abs(conc_y("snv_add", P_strict_old)[0] - float(st.SNV_informed_M2.iloc[0])) < 1e-9, "SNV-additive definition mismatch"
add("misfit.ridge_oldGU.dnv_rho", spearmanr(d.ridge_oldGU, d.Y_mean).correlation, "ridge_oof", len(d), note="SUPERSEDED: frozen OOF ridge with mis-oriented G.U")
# replicate-agreement reference: replicate 1 vs mean of replicates 2-3 (a lower bound on the noise ceiling of the 3-replicate mean)
add("misfit.rep.dnv_rho", spearmanr(d.rep1, d.rep23).correlation, "dnv_reg", len(d), note="replicate 1 vs mean(rep2, rep3)")
add("misfit.rep.e2_all", conc_y("rep1", P_all, "rep23")[0], "dnv_reg", len(P_all), note="replicate 1 vs mean(rep2, rep3)")
add("misfit.rep.e2_strict", conc_y("rep1", P_strict, "rep23")[0], "dnv_reg", len(P_strict), note="replicate 1 vs mean(rep2, rep3)")
_ds = d.loc[P_strict[:, 0], "snv_add"].values - d.loc[P_strict[:, 1], "snv_add"].values
_dy = d.loc[P_strict[:, 0], "Y_mean"].values - d.loc[P_strict[:, 1], "Y_mean"].values
_x = np.sign(_ds) * np.sign(_dy); s_snv = np.where(_x > 0, 1.0, np.where(_x == 0, 0.5, 0.0))
for mdl in models:  # paired node bootstrap of (model - SNV-additive) on the corrected strict strata
    dv = svec_model(mdl, P_strict) - s_snv
    add(f"misfit.delta_vs_snvadd_strict.{mdl}", dv.mean(), "dnv_scores", len(P_strict), *node_ci(dv),
        "model E2-strict minus SNV-additive E2-strict; paired 23-position node bootstrap")
lo_, hi_ = node_ci(s_snv); add("misfit.snvadd.e2_strict_ci", s_snv.mean(), "snv_raw", len(P_strict), lo_, hi_, "node bootstrap")

# --- Hall: label prior, balanced accuracy, predicted-direction bias, effect-size halves
hp = pd.concat([rd("hall_pairs_classic"), rd("hall_pairs_neural"), rd("hall_pairs_tscnn")])
hp = hp[hp.determinate == True].copy()
assert hp.groupby("model").size().eq(3832).all()
hp["absE"] = hp.DeltaE.abs()
axes = {"SEED_CHANGE": "seed", "THREE_PRIME_PAIRING_CHANGE": "3p", "OFFSET_CHANGE": "offset"}
med = hp[hp.model == hp.model.iloc[0]].groupby("pair_family").absE.median()
hp["hi"] = hp.absE > hp.pair_family.map(med)
ref = hp[hp.model == hp.model.iloc[0]]
def ba(g): return np.mean([g[g.experimental_direction == c].direction_correct.mean() for c in (-1, 1)])
rng = np.random.default_rng(26112101)
for fam, ax in axes.items():
    r = ref[ref.pair_family == fam]; maj = np.sign(r.experimental_direction.sum())
    add(f"hall.prior.{ax}", max((r.experimental_direction > 0).mean(), (r.experimental_direction < 0).mean()), "hall_pairs_neural", len(r),
        note=f"constant-direction (majority) baseline; majority direction {int(maj)}")
    add(f"hall.median_absdE.{ax}", med[fam], "hall_pairs_neural", len(r))
    add(f"hall.n_sites.{ax}", pd.concat([r.site_A, r.site_B]).nunique(), "hall_pairs_neural")
    for hi, lab in [(False, "lo"), (True, "hi")]:
        rr = r[r.hi == hi]
        add(f"hall.prior.{ax}.{lab}", max((rr.experimental_direction > 0).mean(), (rr.experimental_direction < 0).mean()), "hall_pairs_neural", len(rr))
    for mdl, g in hp[hp.pair_family == fam].groupby("model"):
        src = hsrc(mdl)
        lo = hi_ = None
        if ax == "offset":  # offset pairs share no sites (204 sites / 102 pairs), so a pair bootstrap is valid
            bs = [ba(g.iloc[rng.integers(0, len(g), len(g))]) for _ in range(10000)]
            lo, hi_ = np.quantile(bs, [0.025, 0.975])
        add(f"hall.ba.{ax}.{mdl}", ba(g), src, len(g), lo, hi_, "balanced accuracy (mean per-direction recall); constant predictor = 0.5" + ("; pair bootstrap B=10000 seed 26112101" if lo is not None else ""))
        add(f"hall.pred_majority.{ax}.{mdl}", (g.predicted_direction == maj).mean(), src, len(g), note="fraction of pairs predicted in the majority direction")
        for hi, lab in [(False, "lo"), (True, "hi")]:
            add(f"hall.acc.{ax}.{lab}.{mdl}", g[g.hi == hi].direction_correct.mean(), src, int((g.hi == hi).sum()), note="accuracy within |dE| half (axis median split)")
for mdl, g in hp.groupby("model"):
    acc = g.direction_correct.mean()
    if mdl in set(h.model):
        s = h.set_index("model").loc[mdl, "overall_accuracy"]; assert abs(acc - s) < 1e-9, f"Hall pair-level accuracy does not reproduce summary for {mdl}"
    add(f"hall.ba.overall.{mdl}", ba(g), hsrc(mdl), len(g))
for (mdl, mir, fam), g in hp.groupby(["model", "miRNA", "pair_family"]):  # miRNA-specific (Figure 4D), all six models
    add(f"hall.mirna.{mir}.{axes[fam]}.{mdl}", g.direction_correct.mean(), hsrc(mdl), len(g), note="descriptive; no interval")
add("hall.prior.overall",max((ref.experimental_direction > 0).mean(), (ref.experimental_direction < 0).mean()), "hall_pairs_neural", len(ref))

# =====================================================================
# STAGE 3: figure/table data for the V4 figure design
# =====================================================================
FIGSRC = os.path.join(os.path.dirname(os.path.abspath(a.out)), "figure_source"); os.makedirs(FIGSRC, exist_ok=True)

# --- miRVerified record-level outcomes (score: 1 WT-favorable, 0.5 tie, 0 MUT-favorable, NaN failure)
rec = tax[["pair_id", "taxonomy_group_final", "wt_site_class", "seed_transition"]].set_index("pair_id")
for mdl in models:
    x = rd(f"r3_{mdl}")
    if "record_id" in x.columns:
        x = x.set_index("record_id"); dlt = x.delta.where(x.status == "SUCCESS"); rec["pmid"] = x.loc[rec.index, "pmid"]
    else:
        x = x.set_index("pair_id"); dlt = x.score_delta
    sc_ = np.where(dlt.isna(), np.nan, np.where(dlt > 0, 1.0, np.where(dlt < 0, 0.0, 0.5)))
    rec[mdl] = pd.Series(sc_, index=dlt.index).loc[rec.index]
    got = [(rec[mdl] == 1).sum(), (rec[mdl] == 0.5).sum(), (rec[mdl] == 0).sum(), rec[mdl].isna().sum()]
    if mdl in set(m.model):
        fzr = m.set_index("model").loc[mdl]
        assert got == [fzr.WT_count, fzr.TIE_count, fzr.MUT_count, fzr.failure_count], f"R3 record file mismatch {mdl}: {got}"
    else:
        for c_, v_ in zip(["WT_count", "TIE_count", "MUT_count", "failure_count"], got): add(f"mv.count.{mdl}.{c_}", int(v_), f"r3_{mdl}")
rec["seedrule"] = np.where(rec.seed_transition.isin(["SEED_DESTROYED", "SEED_WEAKENED"]), 1.0, 0.5)
cl = pd.factorize(rec.pmid)[0]; K = cl.max() + 1
add("mv.n_pmid_clusters", K, "r3_miRBind2", len(rec))
def cluster_ci(mask, col, B=10000, seed=26093003):
    v = rec[col].values; ok = mask & ~np.isnan(v)
    sums = np.bincount(cl[ok], weights=v[ok], minlength=K); cnt = np.bincount(cl[ok], minlength=K)
    r = np.random.default_rng(seed); bs = np.empty(B)
    for i in range(B):
        w = np.bincount(r.integers(0, K, K), minlength=K); bs[i] = (w * sums).sum() / max((w * cnt).sum(), 1)
    return v[ok].mean(), int(ok.sum()), np.quantile(bs, [0.025, 0.975])
# validation: cluster CI reproduces the frozen overall interval for RNAduplex
e_, n_, c_ = cluster_ci(np.ones(len(rec), bool), "RNAduplex")
assert abs(c_[0] - m.set_index("model").loc["RNAduplex", "ci_lower"]) < 1e-9 and abs(c_[1] - m.set_index("model").loc["RNAduplex", "ci_upper"]) < 1e-9
for mdl in [x for x in models if x not in set(m.model)]:
    e_, n_, c_ = cluster_ci(np.ones(len(rec), bool), mdl)
    add(f"mv.overall.{mdl}", e_, f"r3_{mdl}", n_, c_[0], c_[1], "(WT+0.5*TIE)/N_analyzable; PMID-cluster bootstrap B=10000 seed 26093003; computed 2026-11-22")
strata = {"canon": rec.taxonomy_group_final.eq("CANONICAL_EASY").values, "noncanon": rec.taxonomy_group_final.eq("NONCANONICAL_HARD").values}
for sc_name in ["8MER", "7MER_M8", "7MER_A1", "6MER", "NONCANONICAL"]:
    strata[f"site_{sc_name}"] = rec.wt_site_class.eq(sc_name).values
for sname, mask in strata.items():
    add(f"mv.n.{sname}", int(mask.sum()), "mv_tax"); add(f"mv.nclust.{sname}", int(pd.Series(cl[mask]).nunique()), "r3_miRBind2")
    add(f"mv.seedrule.{sname}", rec.seedrule.values[mask].mean(), "mv_tax", int(mask.sum()))
    for mdl in models:
        e_, n_, c_ = cluster_ci(mask, mdl)
        add(f"mv.{sname}.{mdl}", e_, f"r3_{mdl}", n_, c_[0], c_[1], "PMID-cluster bootstrap B=10000 seed 26093003")
# --- paired contrasts on the noncanonical stratum (same PMID clusters resampled for both arms; common support)
CLASSIC, LEARNED = ["RNAduplex", "RNAhybrid", "miRanda"], ["miRBenchCNN_Manakov", "miRBind2"]
def paired_cluster_diff(mask, cols_a, cols_b, B=10000, seed=26112201):
    cols = cols_a + cols_b; ok = mask & rec[cols].notna().all(axis=1).values
    va = rec.loc[ok, cols_a].mean(axis=1).values; vb = rec.loc[ok, cols_b].mean(axis=1).values; c = cl[ok]
    sa = np.bincount(c, weights=va, minlength=K); sb = np.bincount(c, weights=vb, minlength=K); n_ = np.bincount(c, minlength=K)
    r = np.random.default_rng(seed); bs = np.empty(B)
    for i in range(B):
        w = np.bincount(r.integers(0, K, K), minlength=K); bs[i] = ((w * sa).sum() - (w * sb).sum()) / max((w * n_).sum(), 1)
    est = va.mean() - vb.mean(); p = 2 * min((bs <= 0).mean(), (bs >= 0).mean())
    return est, int(ok.sum()), np.quantile(bs, [0.025, 0.975]), max(p, 1 / B)
_m = strata["noncanon"]
e_, n_, c_, p_ = paired_cluster_diff(_m, CLASSIC, LEARNED)
add("mv.contrast.noncanon.classic_minus_learned", e_, "r3_miRBind2", n_, c_[0], c_[1],
    f"mean concordance of RNAduplex/RNAhybrid/miRanda minus mean of Manakov CNN/miRBind2; common support; paired PMID-cluster bootstrap B=10000 seed 26112201; two-sided bootstrap p={p_:.4g}")
if "TargetScanCNN" in models:
    e_, n_, c_, p_ = paired_cluster_diff(_m, CLASSIC, ["TargetScanCNN"])
    add("mv.contrast.noncanon.classic_minus_TargetScanCNN", e_, "r3_TargetScanCNN", n_, c_[0], c_[1],
        f"mean of RNAduplex/RNAhybrid/miRanda minus TargetScanCNN; common support; paired PMID-cluster bootstrap B=10000 seed 26112201; two-sided bootstrap p={p_:.4g}")
for a_ in CLASSIC:
    for b_ in LEARNED:
        e_, n_, c_, p_ = paired_cluster_diff(_m, [a_], [b_])
        add(f"mv.contrast.noncanon.{a_}_minus_{b_}", e_, f"r3_{a_}", n_, c_[0], c_[1],
            f"paired PMID-cluster bootstrap B=10000 seed 26112201; common support; two-sided bootstrap p={p_:.4g}")
# --- training-overlap sensitivity (audit in scoring/overlap_audit; criterion fixed before outcomes were examined)
OVL = R + "overlap/overlap_unit_level.csv"
if os.path.exists(OVL):
    SRC["overlap"] = "overlap/overlap_unit_level.csv"; SHA["overlap"] = sha(OVL)
    ov = pd.read_csv(OVL)
    for task_, g_ in ov.groupby("task"):
        for c_ in [c for c in ov.columns if c.endswith(("_pos", "_any"))]:
            add(f"overlap.{task_}.{c_}", int(g_[c_].sum()), "overlap", len(g_), note="units with >=1 allele/context overlapping a training example of the same miRNA (exact k-mer, k = min(20, len))")
    ovm = ov[ov.task == "miRVerified"].set_index("unit")
    TRAIN_OF = {"miRBenchCNN_Manakov": "Manakov2022_train", "miRBind2": "Manakov2022_train", "Mimosa": "miRAW_train"}
    for mdl, tr_ in TRAIN_OF.items():
        flag = ovm.reindex(rec.index)[f"{tr_}_pos"].fillna(False).astype(bool).values
        for sname, mask in (("overall", np.ones(len(rec), bool)), ("noncanon", strata["noncanon"])):
            add(f"mv.n_overlap.{sname}.{mdl}", int((mask & flag).sum()), "overlap", int(mask.sum()))
            e_, n_, c_ = cluster_ci(mask & ~flag, mdl)
            add(f"mv.{sname}_noOverlap.{mdl}", e_, f"r3_{mdl}", n_, c_[0], c_[1], f"excluding records whose WT or MUT target overlaps a positive {tr_} example; PMID-cluster bootstrap B=10000 seed 26093003")
for mdl in models:  # headroom on the rule-abstained noncanonical stratum: rule = 0.5, ceiling = 1.0
    val = next(r["value"] for r in rows if r["key"] == f"mv.noncanon.{mdl}")
    add(f"mv.headroom.noncanon.{mdl}", (val - 0.5) / 0.5, f"r3_{mdl}", note="(x - 0.5)/(1 - 0.5); 0.5 = seed rule (abstains), 1.0 = ceiling (all refs WT-favorable)")

# --- miSFIT: decomposition coordinates, seed-region E2, E2-all bootstrap CI, headroom
# target position p pairs with miR-17 position 24 - p (perfect complement verified below); seed = miRNA 2-8 = target 16-22
WT = "CTACCTGCACTGTAAGCACTTTG"; MIR17 = "CAAAGTGCTTACAGTGCAGGTAG"
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
assert "".join(comp[c] for c in WT[::-1]) == MIR17, "target is not the perfect complement of miR-17"
seedpos = set(range(16, 23))
regi = reg.set_index("variant_id").loc[d.index]
d["nseed"] = regi.position_1.isin(seedpos).astype(int).values + regi.position_2.isin(seedpos).astype(int).values
region_of_pair = d.groupby("position_pair_id").nseed.first()
labels = {2: "both_seed", 1: "one_seed", 0: "no_seed"}
pair_ids = np.array(sorted(d.position_pair_id.unique()))
def comps_for(P):  # position pair of each comparison
    return d.loc[P[:, 0], "position_pair_id"].values
PA_pair = comps_for(P_all); PS_pair = comps_for(P_strict)
def sgn_model(col, P):  # model: higher oriented score => lower Y
    ds = d.loc[P[:, 0], col].values - d.loc[P[:, 1], col].values; dy = d.loc[P[:, 0], "Y_mean"].values - d.loc[P[:, 1], "Y_mean"].values
    s = -np.sign(ds) * np.sign(dy); return np.where(s > 0, 1.0, np.where(s == 0, 0.5, 0.0))
def sgn_ref(col, P, target="Y_mean"):
    ds = d.loc[P[:, 0], col].values - d.loc[P[:, 1], col].values; dy = d.loc[P[:, 0], target].values - d.loc[P[:, 1], target].values
    s = np.sign(ds) * np.sign(dy); return np.where(s > 0, 1.0, np.where(s == 0, 0.5, 0.0))
series = {mdl: (sgn_model(mdl, P_all), sgn_model(mdl, P_strict)) for mdl in models}
series["snvadd"] = (sgn_ref("snv_add", P_all), sgn_ref("snv_add", P_strict))
series["ridge"] = (sgn_ref("ridge", P_all), sgn_ref("ridge", P_strict))
series["rep"] = (sgn_ref("rep1", P_all, "rep23"), sgn_ref("rep1", P_strict, "rep23"))
pidx_all = pd.Index(pair_ids).get_indexer(PA_pair); NP = len(pair_ids)
r_ = np.random.default_rng(26112102)
draws = [np.bincount(r_.integers(0, NP, NP), minlength=NP) for _ in range(10000)]
for name, (sa, ss) in series.items():
    src = "dnv_scores" if name in models else {"snvadd": "snv_raw", "ridge": "ridge_oof", "rep": "dnv_reg"}[name]
    # same 23-position node bootstrap as E2-strict: comparison weight = w[pos_i] * w[pos_j]
    pa1 = d.loc[P_all[:, 0], "position_1"].values - 1; pa2 = d.loc[P_all[:, 0], "position_2"].values - 1
    bs = [((w[pa1] * w[pa2]) * sa).sum() / (w[pa1] * w[pa2]).sum() for w in NODE_W if (w[pa1] * w[pa2]).sum() > 0]
    add(f"misfit.e2_all_ci.{name}", sa.mean(), src, len(sa), *np.quantile(bs, [0.025, 0.975]), "23-position node bootstrap B=10000 seed 26100301")
    for k, lab in labels.items():
        ma = region_of_pair.loc[PA_pair].values == k; ms = region_of_pair.loc[PS_pair].values == k
        add(f"misfit.e2_all.{lab}.{name}", sa[ma].mean(), src, int(ma.sum()), note=f"{int((region_of_pair == k).sum())} position pairs")
        add(f"misfit.e2_strict.{lab}.{name}", ss[ms].mean() if ms.any() else np.nan, src, int(ms.sum()))
for name, col in [("snvadd", "snv_add"), ("ridge", "ridge"), ("rep", "rep1")]:
    pm_ = d.groupby("position_pair_id")[[col, "Y_mean" if name != "rep" else "rep23"]].mean()
    add(f"misfit.between_pair_rho.{name}", spearmanr(pm_.iloc[:, 0], pm_.iloc[:, 1]).correlation, "dnv_reg", 253)
ceil = conc_y("rep1", P_strict, "rep23")[0]
for mdl in models:
    add(f"misfit.headroom.strict.{mdl}", (conc(mdl, P_strict)[0] - 0.5) / (ceil - 0.5), "dnv_scores",
        note="(E2-strict - 0.5)/(replicate agreement - 0.5); 0.5 = heuristic (ties by construction)")
add("misfit.headroom.strict.snvadd", (s_snv.mean() - 0.5) / (ceil - 0.5), "snv_raw")

# --- Hall: site-node bootstrap for balanced accuracy, |dE| quartile curves, composition, figure source
def node_boot(g, stat, B=10000, seed=26100401):
    sites_ = pd.Index(pd.unique(pd.concat([g.site_A, g.site_B]))); ia = sites_.get_indexer(g.site_A); ib = sites_.get_indexer(g.site_B); S = len(sites_)
    r = np.random.default_rng(seed); out = np.empty(B)
    for i in range(B):
        w = np.bincount(r.integers(0, S, S), minlength=S); out[i] = stat(g, w[ia] * w[ib])
    return np.quantile(out, [0.025, 0.975])
def wba(g, w):
    rr = []
    for c in (-1, 1):
        mm = (g.experimental_direction.values == c); ww = w[mm]
        rr.append((ww * g.direction_correct.values[mm]).sum() / ww.sum() if ww.sum() > 0 else np.nan)
    return np.nanmean(rr)
def wacc(g, w): return (w * g.direction_correct.values).sum() / w.sum()
for mdl in [x for x in hp.model.unique() if x not in set(h.model)]:  # seventh model: accuracy with the same site-node bootstrap
    g_all = hp[hp.model == mdl]; lo_, hi2 = node_boot(g_all, wacc)
    add(f"hall.overall.{mdl}", g_all.direction_correct.mean(), hsrc(mdl), len(g_all), lo_, hi2, "site-node bootstrap B=10000 seed 26100401; computed 2026-11-22")
    for fam, ax in axes.items():
        g = g_all[g_all.pair_family == fam]; lo_, hi2 = node_boot(g, wacc)
        add(f"hall.{ax}.{mdl}", g.direction_correct.mean(), hsrc(mdl), len(g), lo_, hi2, "site-node bootstrap; computed 2026-11-22")
for fam, ax in axes.items():
    sub = hp[hp.pair_family == fam]
    for mdl, g in sub.groupby("model"):
        src = hsrc(mdl)
        lo_, hi2 = node_boot(g, wba)
        add(f"hall.ba_node.{ax}.{mdl}", ba(g), src, len(g), lo_, hi2, "balanced accuracy; site-node bootstrap B=10000 seed 26100401")
        add(f"hall.headroom.{ax}.{mdl}", (ba(g) - 0.5) / 0.5, src, note="(BA - 0.5)/(1 - 0.5); determinate pairs have unanimous replicates, so ceiling = 1")
        q = pd.qcut(g.absE, 4, labels=False, duplicates="drop")
        for qi, gg in g.groupby(q):
            add(f"hall.acc_q.{ax}.q{int(qi)+1}.{mdl}", gg.direction_correct.mean(), src, len(gg),
                note=f"|dE| quartile {int(qi)+1}: {gg.absE.min():.3f}-{gg.absE.max():.3f}")
    r0 = sub[sub.model == "miRBind2"]
    axmaj = np.sign(r0.experimental_direction.sum())
    for qi, gg in r0.groupby(pd.qcut(r0.absE, 4, labels=False, duplicates="drop")):
        add(f"hall.constpred_q.{ax}.q{int(qi)+1}", (gg.experimental_direction == axmaj).mean(), "hall_pairs_neural", len(gg),
            note="accuracy of always predicting the axis-wide majority direction within this |dE| quartile")
        add(f"hall.prior_q.{ax}.q{int(qi)+1}", max((gg.experimental_direction > 0).mean(), (gg.experimental_direction < 0).mean()), "hall_pairs_neural", len(gg),
            note=f"|dE| range {gg.absE.min():.3f}-{gg.absE.max():.3f}")
    add(f"hall.n_pairs.{ax}", len(r0), "hall_pairs_neural")
    for qq in (0.25, 0.5, 0.75): add(f"hall.absdE_q{int(qq*100)}.{ax}", r0.absE.quantile(qq), "hall_pairs_neural", len(r0))
hp[hp.model == "miRBind2"][["pair_id", "miRNA", "pair_family", "DeltaE", "absE", "experimental_direction"]].to_csv(os.path.join(FIGSRC, "hall_pairs_dE.csv"), index=False)
add("hall.n_sites.all", pd.concat([hp.site_A, hp.site_B]).nunique(), "hall_pairs_neural")

# paired axis contrasts (same site-node bootstrap draws), from the frozen Figure 4 plotted table
F4 = R + "figure4/Figure4_values_plotted.csv"
f4 = pd.read_csv(F4); f4sha = hashlib.sha256(open(F4, "rb").read()).hexdigest()
for _, r in f4[f4.panel == "C"].iterrows():
    rows.append(dict(key=f"hall.contrast.{r.contrast}.{r.model}", value=r.estimate, n=None, ci_low=r.ci_lower, ci_high=r.ci_upper,
                     source="figure4/Figure4_values_plotted.csv", source_sha256=f4sha,
                     note="paired site-node bootstrap B=10000; percentile CI"))

# =====================================================================
# Standard chance-corrected statistics (replace the earlier ad-hoc "headroom" ratio)
# - Somers' D_xy = 2C - 1 for concordance / pairwise ordering with ties counted 1/2 (Harrell's C-index convention;
#   Somers 1962). 0 = no information beyond the reference, 1 = perfect.
# - Youden's J = sensitivity + specificity - 1 = 2 * balanced accuracy - 1 (Youden 1950).
# Linear transforms, so the bootstrap interval maps endpoint-to-endpoint.
# =====================================================================
def _lin(key, newkey, note):
    r = next(x for x in rows if x["key"] == key)
    lo_, hi_ = r["ci_low"], r["ci_high"]
    rows.append(dict(key=newkey, value=2 * r["value"] - 1, n=r["n"], ci_low=None if lo_ is None or pd.isna(lo_) else 2 * lo_ - 1,
                     ci_high=None if hi_ is None or pd.isna(hi_) else 2 * hi_ - 1, source=r["source"], source_sha256=r["source_sha256"],
                     note=f"{note}; = 2x({key}) - 1"))
for mdl in models:
    _lin(f"mv.noncanon.{mdl}", f"mv.somersD.noncanon.{mdl}", "Somers' D_xy, noncanonical stratum")
    _lin(f"mv.overall.{mdl}", f"mv.somersD.overall.{mdl}", "Somers' D_xy, all records")
    _lin(f"misfit.e2_strict.{mdl}", f"misfit.somersD.strict.{mdl}", "Somers' D_xy, E2-strict")
    _lin(f"misfit.e2_all_ci.{mdl}", f"misfit.somersD.all.{mdl}", "Somers' D_xy, E2-all")
    for lab in ("both_seed", "one_seed", "no_seed"):
        _lin(f"misfit.e2_all.{lab}.{mdl}", f"misfit.somersD.all.{lab}.{mdl}", f"Somers' D_xy, E2-all, {lab}")
    for ax in ("seed", "3p", "offset"):
        _lin(f"hall.ba_node.{ax}.{mdl}", f"hall.youdenJ.{ax}.{mdl}", f"Youden's J, {ax} axis")
for ref in ("snvadd", "rep", "ridge"):
    for lab in ("both_seed", "one_seed", "no_seed"):
        _lin(f"misfit.e2_all.{lab}.{ref}", f"misfit.somersD.all.{lab}.{ref}", f"Somers' D_xy, E2-all, {lab}, reference")
_lin("misfit.snvadd.e2_strict_ci", "misfit.somersD.strict.snvadd", "Somers' D_xy, E2-strict, SNV-additive reference")
_lin("misfit.rep.e2_strict", "misfit.somersD.strict.rep", "Somers' D_xy, E2-strict, replicate agreement (noise ceiling)")
_lin("misfit.rep.e2_all", "misfit.somersD.all.rep", "Somers' D_xy, E2-all, replicate agreement (noise ceiling)")
_lin("mv.seedrule.overall", "mv.somersD.overall.seedrule", "Somers' D_xy, seed-match rule")
rows[:] = [r for r in rows if ".headroom." not in r["key"]]  # ad-hoc ratio removed

out = pd.DataFrame(rows)
out.to_csv(a.out, index=False, float_format="%.10g")
print(f"wrote {len(out)} rows -> {a.out}")
