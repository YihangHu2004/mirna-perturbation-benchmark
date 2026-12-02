#!/usr/bin/env python3
"""Training-data overlap audit for the learned predictors.

Training sets (as documented by the model authors):
  Manakov CNN  - miRBench AGO2_eCLIP_Manakov2022 train split (miRBench, Zenodo 20540907)
  miRBind2     - same Manakov2022 train split (miRBind2 README: "AGO2 eCLIP Manakov 2022 train / test / leftout")
  Mimosa       - miRAW_Train_Validation.txt shipped in the official Mimosa repository
Overlap criterion (fixed before looking at any outcome): a benchmark target sequence overlaps a training example when the
training example has the same miRNA (identical nucleotides 1-20, U->T) and its target window contains an exact k-mer of
the benchmark target, with k = min(20, len(target)); targets shorter than 15 nt are not assessed. Reported separately for
positive (label 1) and any-label training examples. A record is flagged when its WT or MUT target overlaps.
"""
import gzip, os, pathlib, sys
import pandas as pd

ROOT = pathlib.Path(os.environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))  # directory holding the original model inputs (see README)
HERE = pathlib.Path(__file__).resolve().parent
TRAIN_DIR = pathlib.Path(sys.argv[1])
dna = lambda s: str(s).upper().replace("U", "T")

# ---- benchmark sequences
r = pd.read_csv(ROOT / "MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2/manakov_r3_input_registry.csv")
b1 = pd.DataFrame({"task": "miRVerified", "unit": r.pair_id, "allele": r.allele_state, "mir": r.raw_mirna_sequence.map(dna), "tgt": r.raw_target_sequence.map(dna)})
MIR17 = "CAAAGTGCTTACAGTGCAGGTAG"; WT = MIR17[::-1].translate(str.maketrans("ACGT", "TGCA"))
b2 = pd.DataFrame({"task": ["miSFIT"], "unit": ["WT_MRE"], "allele": ["WT"], "mir": [MIR17], "tgt": [WT]})
h = pd.read_csv(ROOT / "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/02_model_inputs/MANAKOV_HALL_INPUT_REGISTRY.csv")
HM = {"miR-124": "TAAGGCACGCGGTGAATGCCAA", "miR-155": "TTAATGCTAATCGTGATAGGGGT"}
b3 = pd.DataFrame({"task": "Hall", "unit": h.miRNA + "|" + h.site_id, "allele": h.context_id.astype(str), "mir": h.miRNA.map(HM), "tgt": h.target_sequence.map(dna)})
B = pd.concat([b1, b2, b3], ignore_index=True); B["m20"] = B.mir.str[:20]
need = set(B.m20)

def kmers(s, k): return {s[i:i + k] for i in range(len(s) - k + 1)}
# query index: only the benchmark k-mers are stored; training rows are streamed and intersected with it
B["k"] = [min(20, len(t)) if len(t) >= 15 else 0 for t in B.tgt]
Q = {}
for m, t, k in zip(B.m20, B.tgt, B.k):
    if k: Q.setdefault(m, {}).setdefault(k, set()).update(kmers(t, k))
def load(name, path, mcol, gcol, lcol, sep="\t"):
    hit_pos, hit_any = set(), set(); n = 0
    for ch in pd.read_csv(path, sep=sep, usecols=[mcol, gcol, lcol], chunksize=500_000, compression="infer", dtype=str):
        m20 = ch[mcol].str.upper().str.replace("U", "T", regex=False).str[:20]
        keep = m20.isin(Q.keys()); ch = ch[keep]; m20 = m20[keep]; n += len(ch)
        for m, g, l in zip(m20, ch[gcol].str.upper().str.replace("U", "T", regex=False), ch[lcol]):
            for k, qs in Q[m].items():
                for i in range(len(g) - k + 1):
                    s = g[i:i + k]
                    if s in qs:
                        hit_any.add((m, k, s))
                        if str(l).strip() in ("1", "1.0"): hit_pos.add((m, k, s))
    print(name, "training rows with a benchmark miRNA:", n, "hit k-mers any/pos:", len(hit_any), len(hit_pos)); return hit_pos, hit_any
TR = {
    "Manakov2022_train": load("Manakov2022_train", TRAIN_DIR / "Manakov2022_train.tsv.gz", "noncodingRNA", "gene", "label"),
    "miRAW_train": load("miRAW_train", ROOT / "HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/01_environment_validation/model_artifacts/Mimosa/data/miRAW_Train_Validation.txt", "mirna_seq", "mrna_seq", "label"),
}
def hit(hs, m, t, k):
    if not k: return None
    return any((m, k, x) in hs for x in kmers(t, k))
for tn, (hp_, ha_) in TR.items():
    B[f"{tn}_pos"] = [hit(hp_, m, t, k) for m, t, k in zip(B.m20, B.tgt, B.k)]
    B[f"{tn}_any"] = [hit(ha_, m, t, k) for m, t, k in zip(B.m20, B.tgt, B.k)]
B = B.drop(columns=["k"])
B.drop(columns=["m20"]).to_csv(HERE / "overlap_sequence_level.csv", index=False)
# record/unit level: flagged if any allele/context overlaps
cols = [c for c in B.columns if c.endswith("_pos") or c.endswith("_any")]
U = B.groupby(["task", "unit"])[cols].agg(lambda s: bool(s.fillna(False).any())).reset_index()
U.to_csv(HERE / "overlap_unit_level.csv", index=False)
S = U.groupby("task")[cols].sum().astype(int); S.insert(0, "n_units", U.groupby("task").size()); S.to_csv(HERE / "overlap_summary.csv"); print(S.T)
