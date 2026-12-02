#!/usr/bin/env python3
"""Turn TargetScanCNN raw scores into the pair-level formats used by build_paper_numbers.py (same rules as the six models)."""
import os, pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(os.environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))  # directory holding the original model inputs (see README); H = pathlib.Path(__file__).resolve().parent; S = H / "scores_unpadded"
# Task 1: score_delta = S(WT) - S(MUT); failure if either allele failed (same rule as the Manakov/Mimosa pair files)
t1 = pd.read_csv(S / "task1_mirverified_raw.csv").pivot(index="pair_id", columns="allele_state", values="raw_score")
p1 = pd.DataFrame({"pair_id": t1.index, "wt_score": t1.WT.values, "mut_score": t1.MUT.values, "score_delta": (t1.WT - t1.MUT).values}); p1.to_csv(S / "task1_pair_scores.csv", index=False)
print("task1 pairs", len(p1), "scorable", int(p1.score_delta.notna().sum()))
# Task 2: oriented variant scores in the DNV long format
t2 = pd.read_csv(S / "task2_misfit_raw.csv")
t2[["variant_id", "raw_score", "oriented_score", "status"]].assign(model="TargetScanCNN").to_csv(S / "task2_variant_scores.csv", index=False)
# Task 3: site score = mean over the 20 contexts; pairs, determinacy and direction exactly as hall_analyze_extended.py
O = ROOT / "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1"; B = ROOT / "HALL2025_BENCHMARK_REDEFINITION_GATE1_5_R1"; G = ROOT / "PAPER_INTEGRATION_R2_HALL_EXTENSION_20261003/14_HALL_MPRA_PHENOTYPE_CORRECTNESS_RECOVERY_R0"
pairs = pd.read_csv(B / "03_perturbation_pairs/HALL_MATCHED_PERTURBATION_PAIRS.csv").query("pair_qc=='PASS'")
e = pd.read_csv(G / "MPRA_SITE_LEVEL_AUTHORITY_CANDIDATE_R0.csv"); e["site_id"] = e.site; e["E"] = -e.Rs_candidate
ew = e.groupby(["miRNA", "site_id"], as_index=False).E.mean().rename(columns={"E": "E_site"}); rep = e[["miRNA", "site_id", "cell_line", "replicate", "E"]]
rr = rep.merge(pairs[["pair_id", "miRNA", "site_A"]], left_on=["miRNA", "site_id"], right_on=["miRNA", "site_A"]).rename(columns={"E": "EA"})[["pair_id", "cell_line", "replicate", "EA"]]
rb = rep.merge(pairs[["pair_id", "miRNA", "site_B"]], left_on=["miRNA", "site_id"], right_on=["miRNA", "site_B"]).rename(columns={"E": "EB"})[["pair_id", "cell_line", "replicate", "EB"]]
signs = rr.merge(rb, on=["pair_id", "cell_line", "replicate"]).assign(s=lambda d: np.sign(d.EB - d.EA)).groupby("pair_id").s.agg(lambda z: len(z) == 4 and (z != 0).all() and z.nunique() == 1)
t3 = pd.read_csv(S / "task3_hall_raw.csv"); assert len(t3) == 8620 and t3.status.eq("SUCCESS").all()
ss = t3.groupby(["miRNA", "site_id"], as_index=False).oriented_score.mean().rename(columns={"oriented_score": "S"})
x = pairs.merge(ss.rename(columns={"site_id": "site_A", "S": "SA"}), on=["miRNA", "site_A"], how="left").merge(ss.rename(columns={"site_id": "site_B", "S": "SB"}), on=["miRNA", "site_B"], how="left")
x = x.merge(ew.rename(columns={"site_id": "site_A", "E_site": "EA"}), on=["miRNA", "site_A"]).merge(ew.rename(columns={"site_id": "site_B", "E_site": "EB"}), on=["miRNA", "site_B"])
x["DeltaE"] = x.EB - x.EA; x["DeltaS"] = x.SB - x.SA; x["determinate"] = x.pair_id.map(signs).fillna(False)
x["experimental_direction"] = np.sign(x.DeltaE); x["predicted_direction"] = np.sign(x.DeltaS)
x["direction_correct"] = np.where(x.determinate & x.DeltaS.notna(), (x.experimental_direction == x.predicted_direction).astype(float), np.nan)
x.insert(0, "model", "TargetScanCNN")
x = x[["model", "pair_id", "miRNA", "pair_family", "site_A", "site_B", "DeltaE", "DeltaS", "experimental_direction", "predicted_direction", "determinate", "direction_correct"]]
ref = pd.read_csv(O / "06_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv").query("model=='miRBind2'").set_index("pair_id")
xi = x.set_index("pair_id"); assert (xi.determinate == ref.loc[xi.index, "determinate"]).all() and np.allclose(xi.DeltaE, ref.loc[xi.index, "DeltaE"])
x.to_csv(S / "task3_hall_pair_results.csv", index=False); print("task3 pairs", len(x), "determinate", int(x.determinate.sum()))
d = x[x.determinate]; print(d.groupby("pair_family").direction_correct.mean().round(3).to_dict())
