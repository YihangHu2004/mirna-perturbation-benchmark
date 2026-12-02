#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--requests',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
if a.output.exists(): raise SystemExit(f'refusing to overwrite {a.output}')
with a.requests.open(newline='',encoding='utf-8-sig') as f:r=list(csv.DictReader(f))
with a.output.open('w',newline='',encoding='utf-8') as f:
 w=csv.DictWriter(f,fieldnames=['target_sequence','mirna_sequence','label','request_id','record_id','pmid','role','is_E0','is_H3'],delimiter='\t');w.writeheader()
 for x in r:w.writerow({'target_sequence':x['target_sequence'],'mirna_sequence':x['mirna_sequence'],'label':0,'request_id':x['request_id'],'record_id':x['record_id'],'pmid':x['pmid'],'role':x['role'],'is_E0':x['is_E0'],'is_H3':x['is_H3']})
