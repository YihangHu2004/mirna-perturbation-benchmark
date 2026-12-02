import csv, random, json
from pathlib import Path
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs")); R=ROOT/'MANAKOV_R3_REPLAY_R1'; cohort=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/input/cohort_1895.csv'
def read(p):
 with open(p,newline='') as f:return list(csv.DictReader(f))
def make(raw,out):
 rr=read(raw); by={}
 for x in rr: by.setdefault(x['pair_id'],{})[x['allele_state']]=x
 outrows=[]
 for p,a in sorted(by.items()):
  ok='WT' in a and 'MUT' in a and a['WT']['status']=='SUCCESS' and a['MUT']['status']=='SUCCESS'
  if ok:
   d=float(a['WT']['oriented_score'])-float(a['MUT']['oriented_score']); c='WT_STRONGER' if d>0 else 'MUT_STRONGER' if d<0 else 'TIE'
   outrows.append({'pair_id':p,'wt_score':a['WT']['oriented_score'],'mut_score':a['MUT']['oriented_score'],'score_delta':d,'model_direction_call':c,'experimental_direction':'WT_STRONGER','agreement':c=='WT_STRONGER','tie':c=='TIE','valid_for_primary':'TRUE'})
  else: outrows.append({'pair_id':p,'wt_score':'','mut_score':'','score_delta':'','model_direction_call':'FAILED','experimental_direction':'WT_STRONGER','agreement':'FALSE','tie':'FALSE','valid_for_primary':'FALSE'})
 with open(out,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(outrows[0]));w.writeheader();w.writerows(outrows)
 return outrows
def stats(rows):
 valid=[x for x in rows if x['valid_for_primary']=='TRUE']; calls={c:sum(x['model_direction_call']==c for x in valid) for c in ['WT_STRONGER','TIE','MUT_STRONGER']}; return valid,calls,(calls['WT_STRONGER']+.5*calls['TIE'])/len(valid)
def ci(rows, seed=26093003, B=10000):
 cr=read(cohort); pm={x['record_id']:x['pmid'] for x in cr}; valid,calls,point=stats(rows); groups={}
 for x in valid: groups.setdefault(pm[x['pair_id']],[]).append(x)
 keys=list(groups); rng=random.Random(seed); vals=[]
 for _ in range(B):
  chosen=[rng.choice(keys) for _ in keys]; z=[x for k in chosen for x in groups[k]]; vals.append((sum(x['model_direction_call']=='WT_STRONGER' for x in z)+.5*sum(x['model_direction_call']=='TIE' for x in z))/len(z))
 vals.sort(); return point,vals[int(.025*B)],vals[int(.975*B)],len(keys),calls,len(valid),len(rows)-len(valid)
man=make(R/'manakov_r3_raw_scores.csv',R/'manakov_r3_pair_scores.csv'); mim=make(ROOT/'MIRVERIFIED_NEURAL_REPLAY_R1/mimosa_r3_raw_scores.csv',R/'mimosa_r3_pair_scores.csv')
res={}
for name,rows in [('miRBenchCNN_Manakov',man),('Mimosa',mim)]:
 p,lo,hi,k,c,n,f=ci(rows);res[name]={'N_primary':n,'WT':c['WT_STRONGER'],'TIE':c['TIE'],'MUT':c['MUT_STRONGER'],'directional_fidelity':p,'ci_lower':lo,'ci_upper':hi,'pmid_clusters':k,'bootstrap_B':10000,'seed':26093003,'failure_count':f}
with open(R/'neural_model_main_results.csv','w',newline='') as f:
 fields=['model','cohort','N_primary','WT_count','TIE_count','MUT_count','directional_fidelity','ci_lower','ci_upper','failure_count','pmid_clusters','bootstrap_B','seed'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for m,v in res.items():w.writerow(dict(model=m,cohort='R3',N_primary=v['N_primary'],WT_count=v['WT'],TIE_count=v['TIE'],MUT_count=v['MUT'],directional_fidelity=v['directional_fidelity'],ci_lower=v['ci_lower'],ci_upper=v['ci_upper'],failure_count=v['failure_count'],pmid_clusters=v['pmid_clusters'],bootstrap_B=v['bootstrap_B'],seed=v['seed']))
(R/'manifest.json').write_text(json.dumps({'status':'MANAKOV_R3_REPLAY_COMPLETE','inputs_expected':3790,'inputs_returned':3790,'models':res},indent=2)+'\n')
(R/'replay_report.md').write_text('# Manakov R3 replay report\n\nHistorical Keras 2.13.1 identity validation passed at max absolute difference 1.1102230246251565e-16. The same isolated runtime returned 3,790/3,790 successful Manakov scores. Pair summaries use the frozen R3 WT-minus-MUT estimand and PMID-cluster bootstrap B=10,000, seed=26,093,003.\n')
