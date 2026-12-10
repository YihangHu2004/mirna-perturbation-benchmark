# miRNA target-site perturbation benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24747041.svg)](https://doi.org/10.5281/zenodo.24747041)

Code and frozen results for:

> Y. Hu and C. Liao. *Beyond Binding: Defining and Benchmarking Site-Level Perturbation Response in miRNA Target-Site Predictors.* bioRxiv preprint, 2026. [doi:10.64898/2026.12.09.772473](https://doi.org/10.64898/2026.12.09.772473)

The benchmark asks how a predictor's score changes between a wild-type (WT) miRNA target site and a mutant (MUT) site, ΔS = S(WT) − S(MUT). It compares that change with measured functional effects in three experimental resources:

| Task | Resource | Unit | Primary metric |
|---|---|---|---|
| 1 | miRVerified (Haddon et al., 2026) | 1,895 curated WT–MUT records | concordance on the noncanonical stratum |
| 2 | miSFIT (Michaels et al., 2019) | 69 SNVs + 2,277 DNVs of a miR-17 response element | E2-strict pairwise ordering |
| 3 | Hall et al. (2025) | 3,832 determinate site pairs | balanced accuracy by targeting axis |

Seven predictors are evaluated: RNAduplex, RNAhybrid, miRanda, miRBind2, the Manakov CNN, Mimosa and TargetScanCNN. Each metric is paired with a predictor-free reference and, where possible, a replicate-agreement ceiling.

## Quick start: regenerate every number in the paper

```bash
pip install -r requirements.txt
python3 scripts/build_paper_numbers.py   # reads frozen/, writes results/PAPER_NUMBERS.csv (719 rows)
python3 scripts/verify.py                # compares with expected/PAPER_NUMBERS.csv
python3 scripts/pairing_loss_reference.py   # post hoc pairing-loss reference (Task 1), checked against expected/
python3 scripts/revision_analyses.py        # effect detection and the Hall check of the pairing reference (about 1 minute)
```

The run takes a few minutes on a laptop, mostly for the bootstraps (B = 10,000 with fixed seeds). Each row of `PAPER_NUMBERS.csv` records a value, its n and 95% CI, the source file, and that file's SHA-256 hash.

## Repository layout

| Path | Contents |
|---|---|
| `frozen/` | Frozen per-record, per-variant and per-pair predictor scores and outcomes for all three tasks and seven predictors. These are the inputs to `build_paper_numbers.py`, kept at the relative paths the script expects. |
| `scripts/build_paper_numbers.py` | The single script that computes every reported value: metrics, simple references, ceilings, bootstraps, Somers' D and Youden's J. |
| `scripts/verify.py` | Checks that a regenerated table matches the frozen one. |
| `expected/PAPER_NUMBERS.csv` | Frozen results used in the paper. |
| `scripts/pairing_loss_reference.py` | The post hoc pairing-loss reference for Task 1 and its paired contrasts with the predictors (added in v1.0.1). |
| `expected/PAIRING_LOSS_*.csv` | Frozen pairing-loss reference values and contrasts used in the paper. |
| `frozen/pairing_loss_reference/` | Per-record complementarity counts (no sequences) that the pairing-loss reference uses. |
| `expected/PAPER_NUMBERS_unpadded.csv` | TargetScanCNN without end padding (Supplementary Section S3). |
| `scoring/targetscancnn/` | TargetScanCNN scoring, including the padded main run and the unpadded sensitivity run. |
| `revision_analyses/` | Protocol for the revision analyses (`PROTOCOL.md`), the hashes recorded before any outcome was computed (`PROTOCOL.sha256`), and the analysis scripts. |
| `scoring/pairing_loss_reference/` | Recomputes the complementarity counts from a locally rebuilt miRVerified cohort. |
| `scoring/overlap_audit/` | Training-data overlap audit (Supplementary Section S2). |
| `scoring/original_runs/` | The scripts that produced the frozen scores for the other predictors, plus the miSFIT shortcut audit and the Hall pair construction. Folder names follow the original work directories. |
| `data/misfit/`, `data/hall/` | Processed miSFIT and Hall inputs (CC BY 4.0, with attribution metadata). |
| `data/mirverified/` | Instructions and scripts to obtain miRVerified and rebuild the 1,895-record cohort. No miRVerified sequences are redistributed. |
| `environments/` | Runtime specifications. Supplementary Table S1 of the paper lists the exact versions, commits and checkpoint hashes. |
| `external_assets/` | Registries of third-party data and model assets with their sources. |

## Pairing-loss reference (post hoc)

The pairing-loss reference was defined after the predictor results were known, so the paper reports it as a secondary reference rather than a pre-specified endpoint. For a miRNA and a site it counts complementary positions in the best ungapped alignment, using Watson–Crick pairs only (primary) or Watson–Crick plus G·U pairs. It then calls WT stronger when the mutation lowers the count. It uses no thermodynamics and no learned parameters.

`scripts/pairing_loss_reference.py` needs only `frozen/`. To recompute the counts themselves, rebuild the miRVerified cohort (see `data/mirverified/README_ACQUIRE_DATA.md`) and run:

```bash
python3 scoring/pairing_loss_reference/compute_pairing_counts.py   # compares with frozen/pairing_loss_reference/pairing_counts.csv
```

## Revision analyses (protocol fixed in advance)

Two analyses were added after the main analysis: **effect detection** (do predictors change their scores more for Hall site pairs with a reproducible effect than for the 1,208 pairs without one?) and a **check of the pairing-loss reference on Hall** (pairs whose seed-match class does not change). Their pair sets, metrics, bootstrap and decision rules were written into `revision_analyses/PROTOCOL.md` before either was computed. `PROTOCOL.sha256` records the hashes of the protocol and of the sequence features available at that time.

`scripts/revision_analyses.py` recomputes the Hall sequence features from `data/hall/`, checks them against the hashed file, reruns the analyses and compares the results with `expected/REVISION_*.csv`. The output also contains a pre-specified seed-then-pairing rule, which the paper does not report because it did not reach the classical tools. `revision_analyses/mv_seed_class.csv` (seed-match classes only, no sequences) was computed from the locally rebuilt miRVerified cohort.

A later check, **not** in the protocol and computed after the effect-detection results were known, is `revision_analyses/run_effectdetection_seedref.py`: a seed-class-change reference and effect detection restricted to pairs whose two sites share a seed-match class (expected values in `expected/REVISION_EFFECTDETECTION_SEEDREF.csv`; Supplementary Section S4 of the paper).

A second post hoc change, also made after the native-scale effect-detection results were known: `revision_analyses/run_effectdetection_rank.py` converts each predictor's site scores (`revision_analyses/hall_site_scores.csv`, means over the 20 contexts) to within-miRNA percentile ranks and uses the AUC of the absolute rank difference. Unlike the protocol's AUC of |ΔS|, this does not depend on the scale on which a predictor reports (probability vs logit); it is the effect-detection metric of the paper. Native-scale and logit-scale values are in the same output (`expected/REVISION_EFFECTDETECTION_RANK.csv`).

## Re-scoring the predictors (full replay)

Rescoring from raw sequences needs the third-party software and model weights, which this package does not redistribute. Obtain each one from its original provider and check it against the SHA-256 hashes in Supplementary Table S1:

- ViennaRNA 2.7.0
- RNAhybrid 2.1.2
- miRanda 3.3a
- miRBind2
- miRBench 1.0.3 (Manakov CNN)
- Mimosa
- TargetScanCNN (`kslin/miRNA_models`)

Scripts under `scoring/` read inputs from the directory given by the `MIRNA_PROJECT_ROOT` environment variable, which mirrors the layout of the original work directories. They document exactly how the frozen scores were produced, but they are not a one-command pipeline.

## Data and licences

- **Project code:** Apache-2.0. See `LICENSE` and `NOTICE`.
- **miSFIT and Hall processed inputs:** CC BY 4.0. Cite the original studies.
- **miRVerified:** obtain it from the original provider under its terms. This package contains only record identifiers, derived annotations and predictor scores, with no sequences.
- **Model weights:** not included.

See `DATA_LICENSES.md` and `THIRD_PARTY_NOTICES.md` for details.

## Changes

- **v1.0.2:** added rank-scale effect detection (`revision_analyses/run_effectdetection_rank.py`, site scores in `revision_analyses/hall_site_scores.csv`), now the paper's effect-detection metric because it does not depend on the scale on which a predictor reports. On this scale the Manakov CNN detects effects (AUC 0.693), whereas on raw probabilities it is at chance (0.470). Native-scale values are unchanged and remain in the output. Also documented the corrected miSFIT G·U annotation.
- **v1.0.1:** added the post hoc pairing-loss reference for Task 1 (scripts, per-record counts, expected values), the protocol-fixed revision analyses (effect detection; Hall check of the pairing reference), a post hoc seed-class check of effect detection, and the updated paper title. No existing number changed.
- **v1.0.0:** initial release.
- **Note on the miSFIT G·U annotation (all versions):** the G·U status of each substitution, used to build the E2-strict strata, is re-derived from sequence in `scripts/build_paper_numbers.py`, where target position *p* pairs with miR-17 position 24 − *p*. An earlier frozen feature table (`GU_at_pos_*` in `scoring/original_runs/MIRNA_MISFIT_SHORTCUT_AUDIT_R1/`) used the parallel mapping, miRNA position *p*, which is wrong for this antiparallel duplex. That table is kept for the record and the script asserts that it is the parallel mapping; every number in the paper, including the 1,386 E2-strict comparisons in 600 strata, uses the corrected annotation.

## Citation

Please cite the paper and the original data resources and predictors listed in it:

```
Y. Hu and C. Liao, "Beyond Binding: Defining and Benchmarking Site-Level Perturbation Response in miRNA Target-Site Predictors," bioRxiv, 2026. doi:10.64898/2026.12.09.772473
```

Machine-readable metadata are in `CITATION.cff`. The archived code is on Zenodo: version 1.0.0 is [10.5281/zenodo.24747042](https://doi.org/10.5281/zenodo.24747042), and [10.5281/zenodo.24747041](https://doi.org/10.5281/zenodo.24747041) always resolves to the latest version.
