#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Compare results/PAPER_NUMBERS.csv (regenerated) with expected/PAPER_NUMBERS.csv (frozen). Exit 1 on any difference."""
import os, sys
import numpy as np, pandas as pd
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
a = pd.read_csv(os.path.join(H, "expected", "PAPER_NUMBERS.csv")); b = pd.read_csv(os.path.join(H, "results", "PAPER_NUMBERS.csv"))
ok = len(a) == len(b) and (a.key.values == b.key.values).all()
for c in ("value", "n", "ci_low", "ci_high"):
    ok &= bool(np.allclose(a[c].astype(float), b[c].astype(float), rtol=0, atol=1e-9, equal_nan=True))
ok &= bool((a.source_sha256.values == b.source_sha256.values).all())
print(f"{len(b)} numbers; " + ("all match the frozen results" if ok else "MISMATCH"))
sys.exit(0 if ok else 1)
