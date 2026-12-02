"""Fixed-parameter miRanda 3.3a adapter for direct R3 reporter-site scoring."""
from __future__ import annotations

import math
import re
import subprocess
import tempfile
from pathlib import Path

MODEL = "miRanda"
MODEL_VERSION = "miRanda 3.3a"
REPOSITORY_COMMIT = "Bioconda miranda-3.3a-hbdacb55_9; source recipe archived in audit/miranda_bioconda_recipe.yaml"
SCORE_SEMANTICS = "miRanda alignment score; larger values indicate a stronger predicted interaction"
BIN = Path(__file__).resolve().parents[1] / "environments" / "miranda" / "bin" / "miranda"
# The score/energy filters only suppress reporting; these fixed permissive values
# retain the standard scoring algorithm while returning the best valid hit for a
# short reporter/site request. They were set before examining R3 model results.
PARAMETERS = ("-sc", "0", "-en", "0", "-quiet")


def score(request: dict) -> dict:
    try:
        with tempfile.TemporaryDirectory(prefix="r3_miranda_") as temp:
            tempdir = Path(temp)
            query = tempdir / "query.fa"
            target = tempdir / "target.fa"
            query.write_text(f">{request['request_id']}__miRNA\n{request['mirna_sequence']}\n")
            target.write_text(f">{request['request_id']}__target\n{request['target_sequence']}\n")
            proc = subprocess.run(
                [str(BIN), str(query), str(target), *PARAMETERS],
                text=True, capture_output=True, timeout=30, check=False,
            )
        if proc.returncode != 0:
            raise RuntimeError(proc.stderr.strip() or f"exit {proc.returncode}")
        scores = [float(value) for value in re.findall(r"(?im)^\s*Forward:\s*Score:\s*([-+]?\d+(?:\.\d+)?)", proc.stdout)]
        if not scores:
            raise RuntimeError("no miRanda alignment score reported")
        raw = max(scores)
        if not math.isfinite(raw):
            raise ValueError("non-finite score")
        return {"raw_score": raw, "oriented_score": raw, "status": "SUCCESS", "failure_reason": ""}
    except Exception as exc:
        return {"raw_score": "", "oriented_score": "", "status": "FAILED", "failure_reason": f"{type(exc).__name__}: {exc}"}
