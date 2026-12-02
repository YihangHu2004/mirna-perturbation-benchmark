# Third-party notices and compatibility record

This candidate bundles no third-party model weights, checkpoints, third-party predictor source trees, or external executables. Project adapters invoke or document external tools; they do not relicense those tools.

| Component or asset | Included? | Known / declared term | Compatibility disposition |
| --- | --- | --- | --- |
| miSFIT processed data | Yes | CC BY 4.0 | Attribution and processing metadata retained; separate from Apache-2.0 code. |
| Hall processed data | Yes | CC BY 4.0 | Attribution and processing metadata retained; separate from Apache-2.0 code. |
| miRVerified data / R3 rows | No | Source-provider terms | `DOWNLOAD_AND_REBUILD_ONLY`; no redistribution claim. |
| ViennaRNA / RNAduplex | No | External dependency; own notice | Not redistributed. |
| RNAhybrid | No | GPL-2.0 when distributed | Not redistributed; no GPL code included in candidate. |
| miRanda | No | `REDISTRIBUTION_STATUS_UNRESOLVED` | Not redistributed. |
| miRBench / Manakov source and checkpoint | No | Checkpoint terms separate; external asset | Checkpoint excluded; only identity/runtime metadata retained. |
| miRBind2 source and checkpoint | No | Checkpoint terms separate; external asset | Checkpoint excluded. |
| Mimosa source and checkpoint | No | `REDISTRIBUTION_STATUS_UNRESOLVED` | Not redistributed. |

The prior RC1 generic notices are retained in `third_party/` for provenance. This file governs the RC2 candidate disclosure. Any newly copied third-party source, executable, weight, or dataset requires a fresh compatibility review before distribution.
