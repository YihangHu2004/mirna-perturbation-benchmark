#!/usr/bin/env python3
from __future__ import annotations
import csv, hashlib, math
from pathlib import Path
p=Path(__file__).resolve().parents[1]; src=p/'data/mirbind2_official_predictions.tsv'; out=p/'data/record_level_role_scores_mirbind2.csv'; ck=p/'models/miRBind2/models/pairwise_onehot_model_20260105_200141.pt'; adapter=p/'scripts/convert_mirbind2_output.py'
if out.exists():raise SystemExit(f'refusing to overwrite {out}')
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
fields=['request_id','record_id','pmid','model','role','raw_score','oriented_score','status','failure_reason','model_version','repository_commit','checkpoint_sha256','adapter_sha256','input_sha256','environment_id']
with src.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
with out.open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for r in rows:
  x=float(r['prediction_score']); ok=math.isfinite(x)
  w.writerow({'request_id':r['request_id'],'record_id':r['record_id'],'pmid':r['pmid'],'model':'miRBind2','role':r['role'],'raw_score':x if ok else '','oriented_score':x if ok else '','status':'SUCCESS' if ok else 'FAILED','failure_reason':'' if ok else 'non-finite prediction','model_version':'pairwise_onehot_model_20260105_200141','repository_commit':'49a8f0c52984800a434d4e63a4a52dde2356a4e9','checkpoint_sha256':digest(ck),'adapter_sha256':digest(adapter),'input_sha256':digest(src),'environment_id':'mirbind2-pytorch-2.5.1-macos-arm64'})
print(len(rows),digest(out))
