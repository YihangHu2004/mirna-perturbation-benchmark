"""Official ViennaRNA 2.7.0 binding adapter for R3 RNAduplex scoring."""
from __future__ import annotations

import math
import RNA

MODEL = "RNAduplex"
MODEL_VERSION = "ViennaRNA Python bindings 2.7.0"
REPOSITORY_COMMIT = "ViennaRNA/v2.7.0"
SCORE_SEMANTICS = "raw minimum duplex free energy in kcal/mol; lower is stronger"

def score(request: dict) -> dict:
    try:
        answer = RNA.duplexfold(request["mirna_sequence"], request["target_sequence"])
        raw = float(answer.energy)
        if not math.isfinite(raw):
            raise ValueError("non-finite RNAduplex energy")
        return {"raw_score": raw, "oriented_score": -raw, "status": "SUCCESS", "failure_reason": ""}
    except Exception as exc:
        return {"raw_score": "", "oriented_score": "", "status": "FAILED", "failure_reason": f"{type(exc).__name__}: {exc}"}
