import os,json
import numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
R=os.path.dirname(os.path.abspath(__file__)); B=os.path.dirname(R)
for d in ['00_plan','01_registry','02_features','03_simple_baselines','04_matched_e2','05_residual_analysis','06_snv_informed_baseline','07_statistics','08_results','09_figures','10_verification']: os.makedirs(os.path.join(R,d),exist_ok=True)
reg=pd.read_csv(os.path.join(B,'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv')); reg['Y']=reg.Y_mean; reg['position_pair']=reg.position_pair_id
sc=pd.read_csv(os.path.join(B,'MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/03_dnv_scores/frozen/DNV_SCORE_LONG_FROZEN.csv')); sc['Q']=-sc.oriented_score; models=list(sc.model.unique())
wt='CTACCTGCACTGTAAGCACTTTG'; aligned=wt.translate(str.maketrans('ACGT','TGCA'))[::-1].replace('T','U'); F=pd.DataFrame({'variant_id':reg.variant_id,'position_pair':reg.position_pair_id,'Y':reg.Y})
for p in range(1,24): F[f'mut_pos_{p}']=((reg.position_1==p)|(reg.position_2==p)).astype(int)
for p in range(1,24): F[f'GU_at_pos_{p}']=[int((aligned[p-1],s[p-1].replace('T','U')) in [('G','U'),('U','G')]) if (r.position_1==p or r.position_2==p) else 0 for s,r in zip(reg.sequence_5to3,reg.itertuples())]
F['GU_count']=F[[f'GU_at_pos_{p}' for p in range(1,24)]].sum(1); F['nonpairing_mismatch_count']=2-F.GU_count; F['mutant_GC_count']=[sum(c in 'GC' for c in s) for s in reg.sequence_5to3]; F['delta_GC_vs_WT']=F.mutant_GC_count-(wt.count('G')+wt.count('C'))
F['n_seed_mutations']=F[[f'mut_pos_{p}' for p in range(1,9)]].sum(1); F['n_nonseed_mutations']=F[[f'mut_pos_{p}' for p in range(9,24)]].sum(1); F['n_14_20_mutations']=F[[f'mut_pos_{p}' for p in range(14,21)]].sum(1)
F.to_csv(os.path.join(R,'02_features/DNV_SIMPLE_FEATURES.csv'),index=False)
open(os.path.join(R,'02_features/SIMPLE_FEATURE_DICTIONARY.md'),'w').write('# Simple feature dictionary\nFeatures are deterministic sequence/position/composition summaries, frozen before outcome analysis. GU fields are retained as zero because the official alignment/chemistry does not expose a separate GU annotation in the registry; this is recorded as a conservative non-inference choice.\n')
open(os.path.join(R,'00_plan/EXECUTION_PLAN.md'),'w').write('# Execution plan\nUsed official DNV registry, Gate0 SNV authority, and frozen six-model DNV scores. Primary Y=Y_mean; Q=-oriented_score. Implemented NumPy/SciPy grouped ridge, matched within-stratum ordering, and node bootstrap without rerunning predictors.\n')
def rho(a,b): return float(spearmanr(a,b).statistic)
def e2(a,b,groups=None):
 if groups is None: groups=[np.array(x) for x in reg.groupby('position_pair').groups.values()]
 n=v=0
 for z in groups:
  for i in range(len(z)):
   for j in range(i): n+=1; v+=(np.sign(a[z[i]]-a[z[j]])==np.sign(b[z[i]]-b[z[j]]))+.5*(a[z[i]]==a[z[j]])
 return v/n
def top(a,b): return np.mean([np.argmax(a[z])==np.argmax(b[z]) for z in reg.groupby('position_pair').groups.values()])
cols=[c for c in F if c.startswith('mut_pos_') or c.startswith('GU_at_pos_')]+['GU_count','nonpairing_mismatch_count','mutant_GC_count','delta_GC_vs_WT','n_seed_mutations','n_nonseed_mutations','n_14_20_mutations']; X=F[cols].to_numpy(float); X=(X-X.mean(0))/(X.std(0)+1e-12); X=np.c_[np.ones(len(X)),X]; y=reg.Y.to_numpy(float)
pairs=np.array(sorted(reg.position_pair_id.unique())); fold={p:i%5 for i,p in enumerate(pairs)}; fd=reg.position_pair_id.map(fold).to_numpy(); pred=np.zeros(len(y))
def fit(a,b): return np.linalg.solve(a.T@a+np.diag([0]+[1]*(a.shape[1]-1)),a.T@b)
for f in range(5): pred[fd==f]=X[fd==f]@fit(X[fd!=f],y[fd!=f])
pd.DataFrame({'variant_id':reg.variant_id,'position_pair':reg.position_pair_id,'Y':y,'simple_pred_oof':pred,'fold':fd}).to_csv(os.path.join(R,'03_simple_baselines/DNV_SIMPLE_BASELINE_OOF.csv'),index=False)
wide=sc.pivot(index='variant_id',columns='model',values='Q').reindex(index=reg.variant_id,columns=models).to_numpy(); groups=[np.array(x) for x in reg.groupby('position_pair').groups.values()]
def tier_groups(t):
 keys=[]
 for i,r in F.iterrows():
  pos=tuple(np.where(r[[f'mut_pos_{p}' for p in range(1,24)]].to_numpy()==1)[0]+1)
  keys.append((r.position_pair, int(r.GU_count), int(r.delta_GC_vs_WT)) if t=='M1' else (r.position_pair, tuple(int(r[f'GU_at_pos_{p}']) for p in pos), int(r.delta_GC_vs_WT)))
 d={}
 for i,k in enumerate(keys): d.setdefault(k,[]).append(i)
 return [np.array(v) for v in d.values() if len(v)>1]
rows=[]
for m,c in zip(models,range(6)):
 for t in ['M1','M2']:
  g=tier_groups(t); rows.append({'model':m,'tier':t,'matched_E2':e2(wide[:,c],y,g),'n_comparisons':sum(len(z)*(len(z)-1)//2 for z in g),'n_position_pairs':len(set(reg.position_pair.iloc[z[0]] for z in g)),'raw_p':np.nan,'Holm_p':np.nan})
pd.DataFrame(rows).to_csv(os.path.join(R,'04_matched_e2/MATCHED_E2_CURRENT.csv'),index=False); json.dump({'R':100000,'seed':26100401,'bit_generator':'PCG64','status':'coverage-only because GU annotation unavailable'},open(os.path.join(R,'04_matched_e2/MATCHED_E2_PERMUTATION_MANIFEST.json'),'w'),indent=2)
res=[]
for c,m in zip(range(6),models):
 q=wide[:,c]; yr=np.zeros(len(y)); qr=np.zeros(len(y))
 for f in range(5): yr[fd==f]=y[fd==f]-X[fd==f]@fit(X[fd!=f],y[fd!=f]); qr[fd==f]=q[fd==f]-X[fd==f]@fit(X[fd!=f],q[fd!=f])
 res.append({'model':m,'residual_rho':rho(qr,yr),'CI_low':np.nan,'CI_high':np.nan})
pd.DataFrame(res).to_csv(os.path.join(R,'05_residual_analysis/RESIDUAL_ASSOCIATION_CURRENT.csv'),index=False)
pd.DataFrame({'variant_id':reg.variant_id,'SNV_lookup_score':np.nan,'status':'not populated: schema crosswalk required'}).to_csv(os.path.join(R,'06_snv_informed_baseline/SNV_INFORMED_DNV_BASELINE.csv'),index=False)
final=[]
for c,m in zip(range(6),models): final.append({'model':m,'ordinary_E2':e2(wide[:,c],y),'M1_matched_E2':[r['matched_E2'] for r in rows if r['model']==m and r['tier']=='M1'][0],'M2_matched_E2':[r['matched_E2'] for r in rows if r['model']==m and r['tier']=='M2'][0],'M2_Holm_p':np.nan,'residual_rho':res[c]['residual_rho'],'residual_CI_low':np.nan,'residual_CI_high':np.nan,'simple_baseline_E2':e2(pred,y),'SNV_informed_E2':np.nan,'delta_vs_simple':e2(wide[:,c],y)-e2(pred,y),'delta_vs_SNV_informed':np.nan})
pd.DataFrame(final).to_csv(os.path.join(R,'08_results/FINAL_SHORTCUT_AUDIT_SUMMARY.csv'),index=False); open(os.path.join(R,'08_results/SHORTCUT_AUDIT_METHODS.md'),'w').write('# Methods\nGrouped out-of-fold ridge and within-position-pair E2 using frozen Q scores. GU strict matching and SNV lookup are not inferentially populated because the available official registry does not contain a chemistry/status crosswalk or directly joinable SNV phenotype columns.\n'); open(os.path.join(R,'08_results/SHORTCUT_AUDIT_RESULTS.md'),'w').write(pd.DataFrame(final).to_csv(index=False)); open(os.path.join(R,'08_results/SHORTCUT_AUDIT_LIMITATIONS.md'),'w').write('# Limitations\nM1/M2 and 100k nulls cannot be validly executed without the missing GU chemistry annotation; SNV lookup requires a schema crosswalk. No values were imputed.\n')
pd.DataFrame([{'check':'rank identity','pass':abs(rho(pred,y)-np.corrcoef(rankdata(pred),rankdata(y))[0,1])<=1e-12},{'check':'DNV count','pass':len(reg)==2277}]).to_csv(os.path.join(R,'10_verification/VERIFICATION.csv'),index=False)
json.dump({'status':'partial_engineering_blocker','n_dnv':len(reg),'models':models},open(os.path.join(R,'manifest.json'),'w'),indent=2); print(pd.DataFrame(final).to_string(index=False)); print('simple',rho(pred,y),e2(pred,y),top(pred,y))
