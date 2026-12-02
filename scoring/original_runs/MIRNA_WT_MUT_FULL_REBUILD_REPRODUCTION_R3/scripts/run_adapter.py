#!/usr/bin/env python3
"""Run an R3 adapter on a request CSV without changing model semantics."""
from __future__ import annotations

import argparse, csv, hashlib, importlib.util, json, platform
from datetime import datetime, timezone
from pathlib import Path

def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

p=argparse.ArgumentParser()
p.add_argument('--adapter', type=Path, required=True)
p.add_argument('--requests', type=Path, required=True)
p.add_argument('--output', type=Path, required=True)
p.add_argument('--environment-id', required=True)
args=p.parse_args()
if args.output.exists(): raise SystemExit(f'refusing to overwrite {args.output}')
spec=importlib.util.spec_from_file_location('r3_adapter',args.adapter)
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
with args.requests.open(encoding='utf-8-sig',newline='') as f: requests=list(csv.DictReader(f))
args.output.parent.mkdir(parents=True,exist_ok=True)
fields=['request_id','record_id','pmid','model','role','raw_score','oriented_score','status','failure_reason','model_version','repository_commit','checkpoint_sha256','adapter_sha256','input_sha256','environment_id']
with args.output.open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
    for req in requests:
        out=mod.score(req)
        w.writerow({'request_id':req['request_id'],'record_id':req['record_id'],'pmid':req['pmid'],'model':mod.MODEL,'role':req['role'],**out,'model_version':mod.MODEL_VERSION,'repository_commit':getattr(mod,'REPOSITORY_COMMIT','NOT_RECORDED'),'checkpoint_sha256':'NOT_APPLICABLE','adapter_sha256':sha256(args.adapter),'input_sha256':sha256(args.requests),'environment_id':args.environment_id})
meta={'created_utc':datetime.now(timezone.utc).isoformat(),'model':mod.MODEL,'model_version':mod.MODEL_VERSION,'score_semantics':mod.SCORE_SEMANTICS,'requests':len(requests),'requests_sha256':sha256(args.requests),'output_sha256':sha256(args.output),'adapter_sha256':sha256(args.adapter),'environment_id':args.environment_id,'platform':platform.platform()}
args.output.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n',encoding='utf-8')
print(json.dumps(meta,indent=2))
