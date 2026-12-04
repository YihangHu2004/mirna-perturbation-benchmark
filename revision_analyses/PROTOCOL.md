# Revision analyses: protocol fixed before any outcome was computed

Written 2026-12-03, before computing any outcome-based quantity for the analyses below. `PROTOCOL.sha256` records this file's hash. Only sequence features had been computed when it was written (`seq_features.py`: seed-match class and complementarity counts per Hall site and miRVerified record) and stratum sizes (counts of pairs, no outcomes). Predictor results on Hall were already known from the main analysis; the pairing-loss reference and the seed-then-pairing rule had not been evaluated on Hall or for specificity.

Common definitions
- Complementarity count P (Watson–Crick only; WC+G·U as secondary) and seed class C (4 = 8mer, 3 = 7mer-m8, 2 = 7mer-A1, 1 = 6mer, 0 = none) as in `seq_features.py`. Hall site values are means over the 20 contexts, as for the predictor scores.
- References and rules make a call from a score difference; a zero difference is a tie and receives half credit (as for the seed rule in the paper). Predictor values are taken unchanged from the frozen pair files.
- Hall bootstrap: site-node bootstrap (pair weight = product of the two site weights), B = 10,000, seed 26120301. miRVerified: PMID-cluster bootstrap, B = 10,000, seed 26093003 (references) and 26112201 (paired contrasts).

## A. Specificity (Task 3, Hall)
Question: do predictors stay quiet when the sequence change has no reproducible effect?
- Effect pairs: the 3,832 determinate pairs (all four replicates agree in sign). Null pairs: the 1,208 QC-passing pairs whose replicates disagree in sign.
- Metric: AUC of |ΔS| for separating effect from null pairs (ties count ½), per predictor, overall and per axis. Constant score = 0.5. Reference: AUC of |ΔP| (pairing-loss reference).
- Caveat stated in the paper: replicate disagreement indicates a small or absent effect, not a proven zero effect.

## B. Confirmatory replication of "learned classifiers fall below pairing count" (Task 3, Hall)
- Stratum (analogue of the miRVerified noncanonical stratum, where the seed lookup abstains): determinate pairs whose two sites have the same seed class C (n = 2,640: 2,239 seed-axis, 299 3′-axis, 102 offset-axis).
- Primary test: balanced accuracy (BA) of the WC pairing-loss reference minus the mean BA of the two learned binding classifiers (Manakov CNN, miRBind2), with a paired site-node bootstrap 95% CI. Replication is declared if the CI lies above 0; reversal if it lies below 0; otherwise inconclusive.
- Secondary (descriptive): the same contrast per axis; each learned model separately; Mimosa; TargetScanCNN; classical tools minus reference; WC+G·U variant.

## C. Seed-then-pairing rule (SPR)
- Score S = 100·C + P_WC (seed class first; complementarity count breaks ties). No fitted parameters.
- Task 3: BA per axis and overall on determinate pairs, site-node bootstrap; paired contrast with the best predictor on each axis.
- Task 1: concordance overall, canonical, noncanonical (PMID-cluster bootstrap). Stated as not independent: the pairing component was defined after Task-1 results were seen.
- Task 2 (E2-strict) is not computed: substitutions at the same positions leave the WC count and the seed class unchanged, so SPR ties on every E2-strict comparison and scores ½ by Proposition 1(b). This is reported as a limitation of the rule.
- Claim rule: SPR "matches" a predictor if the paired CI includes 0 and "exceeds" it if the CI lies above 0.
