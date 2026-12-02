# miRNA target-site perturbation benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24747042.svg)](https://doi.org/10.5281/zenodo.24747042)

Code and frozen results for:

> *Simple References Explain Much of the Apparent Performance of miRNA Target-Site Predictors under Sequence Perturbation.* Submitted to IEEE Transactions on Computational Biology and Bioinformatics.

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
```

The run takes a few minutes on a laptop, mostly for the bootstraps (B = 10,000 with fixed seeds). Each row of `PAPER_NUMBERS.csv` records a value, its n and 95% CI, the source file, and that file's SHA-256 hash.

## Repository layout

| Path | Contents |
|---|---|
| `frozen/` | Frozen per-record, per-variant and per-pair predictor scores and outcomes for all three tasks and seven predictors. These are the inputs to `build_paper_numbers.py`, kept at the relative paths the script expects. |
| `scripts/build_paper_numbers.py` | The single script that computes every reported value: metrics, simple references, ceilings, bootstraps, Somers' D and Youden's J. |
| `scripts/verify.py` | Checks that a regenerated table matches the frozen one. |
| `expected/PAPER_NUMBERS.csv` | Frozen results used in the paper. |
| `expected/PAPER_NUMBERS_unpadded.csv` | TargetScanCNN without end padding (Supplementary Section S3). |
| `scoring/targetscancnn/` | TargetScanCNN scoring, including the padded main run and the unpadded sensitivity run. |
| `scoring/overlap_audit/` | Training-data overlap audit (Supplementary Section S2). |
| `scoring/original_runs/` | The scripts that produced the frozen scores for the other predictors, plus the miSFIT shortcut audit and the Hall pair construction. Folder names follow the original work directories. |
| `data/misfit/`, `data/hall/` | Processed miSFIT and Hall inputs (CC BY 4.0, with attribution metadata). |
| `data/mirverified/` | Instructions and scripts to obtain miRVerified and rebuild the 1,895-record cohort. No miRVerified sequences are redistributed. |
| `environments/` | Runtime specifications. Supplementary Table S1 of the paper lists the exact versions, commits and checkpoint hashes. |
| `external_assets/` | Registries of third-party data and model assets with their sources. |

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

## Citation

Please cite the paper (see `CITATION.cff`) and the original data resources and predictors listed in it. The archived code is on Zenodo: version 1.0.0 is [10.5281/zenodo.24747042](https://doi.org/10.5281/zenodo.24747042), and [10.5281/zenodo.24747041](https://doi.org/10.5281/zenodo.24747041) always resolves to the latest version.
