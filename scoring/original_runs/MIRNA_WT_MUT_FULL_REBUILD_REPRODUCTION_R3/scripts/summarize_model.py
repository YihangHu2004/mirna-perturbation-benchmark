#!/usr/bin/env python3
"""Create paired WT/MUT results and PMID-cluster bootstrap summaries for one R3 model."""
from __future__ import annotations
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser(); p.add_argument('--scores',type=Path,required=True); p.add_argument('--cohort',type=Path,required=True); p.add_argument('--pairs-out',type=Path,required=True); p.add_argument('--summary-out',type=Path,required=True); args=p.parse_args()
if args.pairs_out.exists() or args.summary_out.exists(): raise SystemExit('refusing to overwrite output')
with args.cohort.open(newline='',encoding='utf-8-sig') as f: cohort={r['record_id']:r for r in csv.DictReader(f)}
roles=defaultdict(dict)
with args.scores.open(newline='',encoding='utf-8-sig') as f:
    for r in csv.DictReader(f): roles[r['record_id']][r['role']]=r
pairs=[]
for rid,c in cohort.items():
    x=roles.get(rid, {}); wt=x.get('WT'); mut=x.get('MUT')
    if not wt or not mut or wt['status']!='SUCCESS' or mut['status']!='SUCCESS':
        status='MISSING'; delta=''; call=''
    else:
        delta=float(wt['oriented_score'])-float(mut['oriented_score']); status='SUCCESS'; call='WT_STRONGER' if delta>0 else ('MUT_STRONGER' if delta<0 else 'TIE')
    pairs.append({'record_id':rid,'pmid':c['pmid'],'model':wt['model'] if wt else '', 'is_E0':c['is_E0'],'is_H3':c['is_H3'],'wt_oriented_score':wt['oriented_score'] if wt else '', 'mut_oriented_score':mut['oriented_score'] if mut else '', 'delta':delta,'call':call,'status':status})
args.pairs_out.parent.mkdir(parents=True,exist_ok=True)
fields=list(pairs[0]);
with args.pairs_out.open('w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(pairs)
def direction(rows):
    n=len(rows); wt=sum(r['call']=='WT_STRONGER' for r in rows); tie=sum(r['call']=='TIE' for r in rows); mut=sum(r['call']=='MUT_STRONGER' for r in rows)
    return n,wt,tie,mut,(wt+.5*tie)/n if n else None
def boot(rows,seed=26093003,B=10000):
    groups=defaultdict(list)
    for r in rows: groups[r['pmid']].append(1 if r['call']=='WT_STRONGER' else .5 if r['call']=='TIE' else 0)
    values=list(groups.values()); rng=np.random.default_rng(seed); out=np.empty(B)
    for i in range(B):
        chosen=rng.integers(0,len(values),len(values)); vals=[v for j in chosen for v in values[j]]; out[i]=np.mean(vals)
    return float(np.quantile(out,.025)),float(np.quantile(out,.975)),len(values)
successful=[r for r in pairs if r['status']=='SUCCESS']
summary=[]
for label,rows,denominator in [
    ('ALL', successful, len(cohort)),
    ('E0', [r for r in successful if r['is_E0']=='TRUE'], sum(r['is_E0']=='TRUE' for r in cohort.values())),
    ('H3', [r for r in successful if r['is_H3']=='TRUE'], sum(r['is_H3']=='TRUE' for r in cohort.values())),
]:
    n,wt,tie,mut,d=direction(rows); lo,hi,clusters=boot(rows)
    summary.append({'model':successful[0]['model'],'stratum':label,'N':n,'coverage':n/denominator,'WT':wt,'TIE':tie,'MUT':mut,'Directional':d,'ci_95_low':lo,'ci_95_high':hi,'pmid_clusters':clusters,'bootstrap_B':10000,'seed':26093003})
e0=next(x for x in summary if x['stratum']=='E0')['Directional']; h3=next(x for x in summary if x['stratum']=='H3')['Directional']
summary.append({'model':successful[0]['model'],'stratum':'DELTA_E0_H3','N':'','coverage':'','WT':'','TIE':'','MUT':'','Directional':e0-h3,'ci_95_low':'','ci_95_high':'','pmid_clusters':'','bootstrap_B':10000,'seed':26093003})
with args.summary_out.open('w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
print(json.dumps(summary,indent=2))
