#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Frozen R3 selection contract adapted from the authoritative prepare_inputs.py.
import csv,hashlib,json,sys
from pathlib import Path
root=Path(__file__).parent; reg=root/'external/gate0_record_registry.csv'; out=root/'local_r3'
if not reg.exists(): raise SystemExit('FAIL_CLOSED: Gate-0 registry absent; construct it locally from official miRVerified source before continuing')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
if sha(reg)!='cc1241d5bf74828cdc79e8e7ee9ed507bc8b781efc2fc3b95ad8110b942c989e': raise SystemExit('FAIL_CLOSED: Gate-0 registry hash mismatch')
rows=list(csv.DictReader(reg.open(encoding='utf-8-sig'))); c=sorted((r for r in rows if r['record_status_gate0']=='ELIGIBLE'),key=lambda r:r['perturbation_id'])
if len(c)!=1895: raise SystemExit(f'FAIL_CLOSED: expected 1895, found {len(c)}')
out.mkdir(exist_ok=True); fields=['record_id','source_record_id','pmid','mirna_raw','mirna_sequence','target_gene','wt_sequence','mut_sequence','is_E0','is_H1','is_H2','is_H3','is_H4','primary_gate0_stratum','source_file_sha256','source_row_number']
with (out/'cohort_1895.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();
 for r in c:w.writerow({'record_id':r['perturbation_id'],'source_record_id':r['source_record_id'],'pmid':r['pmid'],'mirna_raw':r['mirna_raw'],'mirna_sequence':r['mirna_sequence'],'target_gene':r['gene_normalized'],'wt_sequence':r['wt_sequence_normalized'],'mut_sequence':r['mut_sequence_normalized'],'is_E0':r['is_E0'],'is_H1':r['is_H1'],'is_H2':r['is_H2'],'is_H3':r['is_H3'],'is_H4':r['is_H4'],'primary_gate0_stratum':r['primary_gate0_stratum'],'source_file_sha256':r['source_file_sha256'],'source_row_number':r['source_row_number']})
h=sha(out/'cohort_1895.csv'); expected='e5b65d4ec0014a888ce63ac3f494428e2a8b7c61e81c0da398ebcb7f32885f83'
if h!=expected: raise SystemExit(f'FAIL_CLOSED: cohort hash mismatch {h}')
print('R3_BUILD_PASS',h)
