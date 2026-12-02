#!/usr/bin/env python3
"""Score TargetScanCNN (McGeary et al. 2019; miRBench 1.0.3 TargetScanCnn_McGeary2019) on all three tasks.

Official inference path (miRBench predictor/encoder, commit 6a9c9cc): the first 10 nt of the miRNA are paired with every
12-nt window of the target; the score is the maximum predicted log K_A over windows (higher = stronger binding).
Inputs are the exact target sequences already given to the Manakov CNN in each task (no new padding or flanks):
  Task 1  miRVerified R3      MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2/manakov_r3_input_registry.csv (raw_target_sequence)
  Task 2  miSFIT              69 SNVs (MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/inputs.csv) + 2,277 DNVs (dnv_registry.csv) + WT
  Task 3  Hall                HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/02_model_inputs/MANAKOV_HALL_INPUT_REGISTRY.csv (50-nt locus)
Ends: the checkpoint was trained with 12-mers whose first or last 1-3 positions are the unknown token X (McGeary et al.,
miRNA_models cnn/generate_12mer_kds.py, generate_12mers), so that sites at a sequence end can be scored. We therefore pad
every target with XXX on both sides (model-native convention, no biological flank is invented). Without it, a seed match at
the 3' end of an isolated site (e.g. the 23-nt miSFIT MRE) never falls inside any 12-nt window and the max picks an
unrelated window. Targets shorter than 12 nt before padding are recorded as failures (same eligibility as before).
"""
PAD = ""  # SENSITIVITY: no end padding
import hashlib, os, sys, pathlib
import numpy as np, pandas as pd
import tensorflow as tf
tf.compat.v1.disable_eager_execution()

ROOT = pathlib.Path(os.environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))  # directory holding the original model inputs (see README)
OUT = pathlib.Path(__file__).resolve().parent / "scores_unpadded"; OUT.mkdir(exist_ok=True)
CK = pathlib.Path(sys.argv[1])  # directory holding model-100.{meta,index,data-00000-of-00001}
SHA = {f: hashlib.sha256((CK / f).read_bytes()).hexdigest() for f in ("model-100.meta", "model-100.index", "model-100.data-00000-of-00001")}
MIR17 = "CAAAGTGCTTACAGTGCAGGTAG"; HALL_MIR = {"miR-124": "UAAGGCACGCGGUGAAUGCCAA", "miR-155": "UUAAUGCUAAUCGUGAUAGGGGU"}

NT = {"A": 0, "T": 1, "C": 2, "G": 3, "X": 4}; TAB = np.ones([5, 4]) / 4.0; TAB[:4] = np.eye(4)
def oh(s): return TAB[[NT[c] for c in s]].flatten()
def encode(mir, tgt):  # identical to miRBench TargetScanCnnEncoder.prepare_data for one sample
    mir = mir.upper().replace("U", "T"); tgt = tgt.upper().replace("U", "T")
    tgt = PAD + tgt + PAD; m = oh(mir[:10]); return np.stack([np.outer(m, oh(tgt[i:i + 12])) for i in range(len(tgt) - 11)])

sess = tf.compat.v1.Session(); saver = tf.compat.v1.train.import_meta_graph(str(CK / "model-100.meta")); saver.restore(sess, str(CK / "model-100"))
g = tf.compat.v1.get_default_graph()
T = dict(d=g.get_tensor_by_name("dropout_rate:0"), p=g.get_tensor_by_name("phase_train:0"), x=g.get_tensor_by_name("combined_x:0"), y=g.get_tensor_by_name("final_layer/pred_ka:0"))
def score(mir, tgt):
    if len(tgt) < 12 or not set(tgt.upper().replace("U", "T")) <= set("ACGT"): return np.nan
    return float(sess.run(T["y"], {T["d"]: 0.0, T["p"]: False, T["x"]: encode(mir, tgt)}).flatten().max())
def run(df, mcol, tcol, name):
    df = df.copy(); df["raw_score"] = [score(a, b) for a, b in zip(df[mcol], df[tcol])]
    df["oriented_score"] = df.raw_score; df["status"] = np.where(df.raw_score.notna(), "SUCCESS", "FAILED")
    df["model"] = "TargetScanCNN"; df["checkpoint_sha256_meta"] = SHA["model-100.meta"]
    df.to_csv(OUT / f"{name}.csv", index=False); print(name, len(df), "success", int(df.status.eq("SUCCESS").sum()))

# Task 1
r = pd.read_csv(ROOT / "MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2/manakov_r3_input_registry.csv")
run(r[["pair_id", "allele_state", "raw_mirna_sequence", "raw_target_sequence"]], "raw_mirna_sequence", "raw_target_sequence", "task1_mirverified_raw")
# Task 2
s = pd.read_csv(ROOT / "MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/inputs.csv").rename(columns={"gene": "sequence_5to3"})[["variant_id", "sequence_5to3"]]
d = pd.read_csv(ROOT / "MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv")[["variant_id", "sequence_5to3"]]
WTSEQ = MIR17[::-1].translate(str.maketrans("ACGT", "TGCA"))  # perfect reverse complement of miR-17 (the miSFIT WT MRE)
assert s.set_index("variant_id").loc["P1_C>A", "sequence_5to3"] == "A" + WTSEQ[1:]
wt = pd.DataFrame({"variant_id": ["WT"], "sequence_5to3": [WTSEQ]})
x = pd.concat([wt, s, d], ignore_index=True); x["mirna"] = MIR17
run(x, "mirna", "sequence_5to3", "task2_misfit_raw")
# Task 3
h = pd.read_csv(ROOT / "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/02_model_inputs/MANAKOV_HALL_INPUT_REGISTRY.csv"); h["mirna"] = h.miRNA.map(HALL_MIR)
run(h[["miRNA", "site_id", "context_id", "mirna", "target_sequence", "input_sha256"]], "mirna", "target_sequence", "task3_hall_raw")
pd.Series(SHA).to_csv(OUT / "checkpoint_sha256.csv", header=["sha256"])
