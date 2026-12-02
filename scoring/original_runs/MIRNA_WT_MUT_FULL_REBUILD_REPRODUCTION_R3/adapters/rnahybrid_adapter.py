"""RNAhybrid 2.1.2 adapter using compact, one-best-hit output."""
from __future__ import annotations
import math, subprocess
from pathlib import Path

MODEL='RNAhybrid'
MODEL_VERSION='RNAhybrid 2.1.2'
REPOSITORY_COMMIT='RNAhybrid 2.1.2 Debian source release'
SCORE_SEMANTICS='raw minimum hybridization free energy in kcal/mol; lower is stronger'
BIN=Path(__file__).resolve().parents[1]/'environments/rnahybrid/bin/RNAhybrid'

def score(request: dict) -> dict:
    try:
        proc=subprocess.run([str(BIN),'-m','10000','-b','1','-c','-s','3utr_human','-p','1.0',request['target_sequence'],request['mirna_sequence']], text=True, capture_output=True, timeout=30, check=False)
        if proc.returncode != 0: raise RuntimeError(proc.stderr.strip() or f'exit {proc.returncode}')
        lines=[x for x in proc.stdout.splitlines() if x.strip()]
        if not lines: raise RuntimeError('no RNAhybrid hit')
        fields=lines[0].split(':')
        # Compact output: target-id:target-length:query-id:query-length:energy:...
        raw=float(fields[4])
        if not math.isfinite(raw): raise ValueError('non-finite energy')
        return {'raw_score':raw,'oriented_score':-raw,'status':'SUCCESS','failure_reason':''}
    except Exception as exc:
        return {'raw_score':'','oriented_score':'','status':'FAILED','failure_reason':f'{type(exc).__name__}: {exc}'}
