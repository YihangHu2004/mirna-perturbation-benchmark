#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Per-record complementarity counts for the post hoc pairing-loss reference (miRVerified, Task 1).

P(m, x) is the maximum, over all ungapped alignments of the miRNA m (5'->3') against the reversed site x
(3'->5'), of the number of complementary positions. Two variants: Watson-Crick pairs only ("wc", primary)
and Watson-Crick plus G.U wobble ("wcgu"). No thermodynamics, no learned parameters.

Input:  data/mirverified/local_r3/cohort_1895.csv, rebuilt by data/mirverified/build_r3_from_v3.py
        (not redistributed; see data/mirverified/README_ACQUIRE_DATA.md).
Output: counts only, no sequences. By default the result is compared with
        frozen/pairing_loss_reference/pairing_counts.csv; pass --write to overwrite that file.
"""
import argparse, os, sys
import pandas as pd

H = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ap = argparse.ArgumentParser()
ap.add_argument("--cohort", default=os.path.join(H, "data", "mirverified", "local_r3", "cohort_1895.csv"))
ap.add_argument("--write", action="store_true")
a = ap.parse_args()
FROZEN = os.path.join(H, "frozen", "pairing_loss_reference", "pairing_counts.csv")

WC = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")}
GU = WC | {("G", "U"), ("U", "G")}


def pairs(mirna, site, allowed):
    m = mirna.upper().replace("T", "U"); t = site.upper().replace("T", "U")[::-1]  # site 3'->5'
    best = 0
    for off in range(-len(t) + 1, len(m)):
        best = max(best, sum(1 for i in range(len(m)) if 0 <= i - off < len(t) and (m[i], t[i - off]) in allowed))
    return best


if not os.path.exists(a.cohort):
    sys.exit(f"cohort not found: {a.cohort}\nRebuild it first (data/mirverified/README_ACQUIRE_DATA.md).")
c = pd.read_csv(a.cohort).set_index("record_id").sort_index()
out = pd.DataFrame(index=c.index); out.index.name = "pair_id"
for name, allowed in [("wc", WC), ("wcgu", GU)]:
    out[f"P_wt_{name}"] = [pairs(m, s, allowed) for m, s in zip(c.mirna_sequence, c.wt_sequence)]
    out[f"P_mut_{name}"] = [pairs(m, s, allowed) for m, s in zip(c.mirna_sequence, c.mut_sequence)]
if a.write:
    out.to_csv(FROZEN); print(f"wrote {len(out)} records to {FROZEN}")
else:
    f = pd.read_csv(FROZEN, index_col=0).sort_index()
    ok = f.index.equals(out.index) and (f.values == out.values).all()
    print(f"{len(out)} records; " + ("counts match the frozen file" if ok else "MISMATCH with the frozen file"))
    sys.exit(0 if ok else 1)
