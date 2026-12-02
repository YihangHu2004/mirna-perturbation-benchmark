#!/usr/bin/env python3
"""Check that every decimal number in MANUSCRIPT_V3.md matches a value in PAPER_NUMBERS_V3.csv.

A decimal x shown with k places matches if some table value v (value, ci_low, ci_high, or 1-v
is NOT allowed) satisfies |round(v, k) - x| < 1e-9, or |v - x| <= 0.5*10^-k (half-up rounding).
Numbers in the internal header (before the first '# I.') are skipped. Unmatched numbers are listed;
an exit code of 1 means at least one unmatched decimal.
"""
import os, re, sys
import pandas as pd

H = os.path.dirname(os.path.abspath(__file__))
t = pd.read_csv(os.path.join(H, "PAPER_NUMBERS_V3.csv"))
vals = pd.concat([t.value, t.ci_low, t.ci_high]).dropna().astype(float).tolist()
# derived quantities quoted in text (each documented here)
derived = {
    "share CANONICAL_EASY 1696/1895": 1696 / 1895, "share NONCANONICAL_HARD 182/1895": 182 / 1895,
    "share OTHER_GATE0 17/1895": 17 / 1895, "Mimosa tie share 180/1895": 180 / 1895,
    "permutation/Holm threshold": 0.001, "0.5 reference": 0.5, "Q_ALT rank values": 0.0,
    "E2 tie fraction miRanda": 0.5800, "E2 tie fraction RNAhybrid": 0.2885, "E2 tie fraction RNAduplex": 0.1570,
}
tv = t.set_index("key").value
derived["margin over seed rule, RNAduplex"] = tv["mv.overall.RNAduplex"] - tv["mv.seedrule.overall"]
derived["margin over seed rule, miRanda"] = tv["mv.overall.miRanda"] - tv["mv.seedrule.overall"]
vals += list(derived.values())
for n in t.note.dropna():  # tie fractions recorded in notes
    vals += [float(x) for x in re.findall(r"tie fraction ([0-9.]+)", n)]

text = open(os.path.join(H, "MANUSCRIPT_V3.md"), encoding="utf-8").read()
body = text[text.index("# I. INTRODUCTION"):]
bad = []
for m in re.finditer(r"(?<![\w.])[−-]?\d+\.\d+%?", body):
    s = m.group(0); pct = s.endswith("%"); s2 = s.rstrip("%").replace("−", "-")
    x = abs(float(s2)); k = len(s2.split(".")[1])
    if pct: x /= 100; k += 2
    if re.match(r"\d+\.\d+\.\d+", body[m.start():m.start() + 12]): continue  # version strings
    ok = any(abs(abs(v) - x) <= 0.5 * 10 ** -k + 1e-12 for v in vals)
    if not ok:
        line = body.count("\n", 0, m.start()) + text[:text.index("# I. INTRODUCTION")].count("\n") + 1
        bad.append((line, m.group(0), body[max(0, m.start() - 60):m.end() + 20].replace("\n", " ")))
for b in bad: print(f"line {b[0]}: {b[1]}  …{b[2]}…")
print(f"{len(bad)} unmatched decimal(s)")
sys.exit(1 if bad else 0)
