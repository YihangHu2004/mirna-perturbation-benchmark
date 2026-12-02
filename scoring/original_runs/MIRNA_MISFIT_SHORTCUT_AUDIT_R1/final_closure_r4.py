import os,json,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
import run_audit as a
R=a.R; reg=a.reg; y=a.y; W=a.wide; models=a.models; groups=a.tier_groups('M2')
ia=[]; ib=[]
for g in groups:
 for i in range(len(g)):
  for j in range(i): ia.append(g[i]); ib.append(g[j])
ia=np.array(ia); ib=np.array(ib); n=len(ia)
def e2(x,z):
 sx=np.sign(x[ia]-x[ib]); sz=np.sign(z[ia]-z[ib]); return float(np.mean((sx==sz)+.5*(sx==0)))
mc=np.array([(np.sign(W[:,c][ia]-W[:,c][ib])==np.sign(y[ia]-y[ib]))+.5*(W[:,c][ia]==W[:,c][ib]) for c in range(6)])
sc=(np.sign(a.pred[ia]-a.pred[ib])==np.sign(y[ia]-y[ib]))+.5*(a.pred[ia]==a.pred[ib]); simple=e2(a.pred,y)
sn=pd.read_csv(os.path.join(a.B,'MIRNA_MISFIT_BIOLOGICAL_CALIBRATION_GATE0_R1/data/processed/MISFIT_SNV_69_RAW.csv')); lookup={(int(r.position),r.ALT_base):r.reported_mean for _,r in sn.iterrows()}; sv=np.array([lookup[(int(r.position_1),r.alt_base_1)]+lookup[(int(r.position_2),r.alt_base_2)] for _,r in reg.iterrows()]); snvc=(np.sign(sv[ia]-sv[ib])==np.sign(y[ia]-y[ib]))+.5*(sv[ia]==sv[ib]); snvm=e2(sv,y)
node=np.vstack([reg.position_1.to_numpy(),reg.position_2.to_numpy()]).T-1; pairidx=(node[:,0][ia],node[:,1][ia]);
def weights(w): return w[node[:,0][ia]]*w[node[:,1][ia]]
B=10000; rng=np.random.Generator(np.random.PCG64(26100501)); bm=np.empty((B,6)); bs=np.empty(B); bd=np.empty((B,6)); bsn=np.empty((B,6))
for b in range(B):
 w=rng.multinomial(23,np.ones(23)/23); wt=weights(w); bm[b]=np.sum(mc*wt,axis=1)/wt.sum(); bs[b]=np.sum(sc*wt)/wt.sum(); bd[b]=bm[b]-bs[b]; bsn[b]=bm[b]-np.sum(snvc*wt)/wt.sum()
pd.DataFrame([{'model':m,'model_M2':e2(W[:,i],y),'simple_M2':simple,'Delta':e2(W[:,i],y)-simple,'bootstrap_mean_Delta':bd[:,i].mean(),'CI_low':np.quantile(bd[:,i],.025),'CI_high':np.quantile(bd[:,i],.975),'valid_B':B} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP_FINAL.csv'),index=False)
pd.DataFrame([{'model':m,'model_M2':e2(W[:,i],y),'SNV_informed_M2':snvm,'Delta':e2(W[:,i],y)-snvm,'bootstrap_mean_Delta':bsn[:,i].mean(),'CI_low':np.quantile(bsn[:,i],.025),'CI_high':np.quantile(bsn[:,i],.975),'valid_B':B} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/M2_MODEL_VS_SNV_INFORMED_PAIRED_BOOTSTRAP_FINAL.csv'),index=False)
pd.DataFrame([{'metric':'n_tie','value':int(np.sum(sc==.5))},{'metric':'n_non_tie','value':int(np.sum(sc!=.5))},{'metric':'tie_fraction','value':float(np.mean(sc==.5))}]).to_csv(os.path.join(R,'08_results/M2_STRICT_SIMPLE_BASELINE.csv'),index=False)
# replicate sensitivity: fixed M2 universe and fixed cross-fitting folds
rep=[]
for c,m in enumerate(models):
 vals=[]; rhos=[]
 for col in ['Y_rep1','Y_rep2','Y_rep3']:
  yy=reg[col].to_numpy(); vals.append(e2(W[:,c],yy)); yr=np.zeros(len(yy)); qr=np.zeros(len(yy))
  for f in range(5): yr[a.fd==f]=yy[a.fd==f]-a.X[a.fd==f]@a.fit(a.X[a.fd!=f],yy[a.fd!=f]); qr[a.fd==f]=W[a.fd==f,c]-a.X[a.fd==f]@a.fit(a.X[a.fd!=f],W[a.fd!=f,c])
  rhos.append(spearmanr(qr,yr).statistic)
 rep.append({'model':m,'M2_mean':e2(W[:,c],y),'M2_rep1':vals[0],'M2_rep2':vals[1],'M2_rep3':vals[2],'M2_same_direction':all(v>.5 for v in vals),'residual_mean':a.res[c]['residual_rho'] if hasattr(a,'res') else np.nan,'residual_rep1':rhos[0],'residual_rep2':rhos[1],'residual_rep3':rhos[2],'residual_same_direction':all(v>0 for v in rhos)})
pd.DataFrame(rep).to_csv(os.path.join(R,'08_results/SHORTCUT_AUDIT_REPLICATE_SENSITIVITY_FINAL.csv'),index=False)
# old artifacts are retained but inactive
sup=[
 {'artifact':'MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/04_statistics/common_estimand/COMMON_E2_CURRENT.csv','status':'ACTIVE_REFERENCE','reason':'correct ordinary E2 authority','replacement':'same file','active_in_primary':'YES'},
 {'artifact':'MIRNA_MISFIT_SHORTCUT_AUDIT_R1/08_results/MATCHED_E2_CURRENT.csv','status':'INVALID_SUPERSEDED','reason':'wrong pre-match coverage and universe','replacement':'M2_STRICT_E2_INFERENCE.csv','active_in_primary':'NO'},
 {'artifact':'MIRNA_MISFIT_SHORTCUT_AUDIT_R1/08_results/M2_MATCHED_E2_INFERENCE.csv','status':'INVALID_SUPERSEDED','reason':'permutation used wrong M2 universe','replacement':'M2_STRICT_E2_INFERENCE.csv','active_in_primary':'NO'},
 {'artifact':'MIRNA_MISFIT_SHORTCUT_AUDIT_R1/08_results/M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP.csv','status':'INVALID_SUPERSEDED','reason':'simple arm did not share node weights','replacement':'M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP_FINAL.csv','active_in_primary':'NO'},
 {'artifact':'wrong model-column mapping outputs','status':'INVALID_SUPERSEDED','reason':'pivot column order mismatch','replacement':'MODEL_COLUMN_CROSSWALK.csv','active_in_primary':'NO'},
 {'artifact':'old int8-overflow E2 artifacts','status':'INVALID_SUPERSEDED','reason':'dtype overflow','replacement':'COMMON_E2_CURRENT.csv','active_in_primary':'NO'}]
pd.DataFrame(sup).to_csv(os.path.join(R,'08_results/FINAL_SUPERSESSION_REGISTRY.csv'),index=False)
print(pd.DataFrame(rep).to_string(index=False)); print('tie',np.mean(sc==.5),'simple',simple,'snv',snvm)
open(os.path.join(R,'08_results/M2_INFERENCE_SUPERSESSION.md'),'w').write('# M2 inference supersession\n\nThe prior M2 inference used the invalid 253-stratum/9108-comparison pre-match universe. It is superseded by the strict authority: 656 strata, 1699 variants, 1622 comparisons. The replacement is M2_STRICT_E2_INFERENCE.csv and associated strict bootstrap outputs.\n')
auth={'strict_M2_contract':'position_pair + GU_i + GU_j + delta_GC_vs_WT','n_position_pairs':253,'n_strata':656,'n_variants':1699,'n_comparisons':1622,'active_files':['M2_MATCHED_E2_INFERENCE.csv','M2_STRICT_BOOTSTRAP_CI.csv','M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP_FINAL.csv','M2_MODEL_VS_SNV_INFORMED_PAIRED_BOOTSTRAP_FINAL.csv','RESIDUAL_ASSOCIATION_BOOTSTRAP.csv','SHORTCUT_AUDIT_REPLICATE_SENSITIVITY_FINAL.csv','FINAL_SUPERSESSION_REGISTRY.csv']}
json.dump(auth,open(os.path.join(R,'SHORTCUT_AUDIT_CURRENT_AUTHORITY.json'),'w'),indent=2)
ci=pd.read_csv(os.path.join(R,'08_results/M2_STRICT_BOOTSTRAP_CI.csv')); inf=pd.read_csv(os.path.join(R,'08_results/M2_MATCHED_E2_INFERENCE.csv')); sm=pd.read_csv(os.path.join(R,'08_results/M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP_FINAL.csv')); snvdf=pd.read_csv(os.path.join(R,'08_results/M2_MODEL_VS_SNV_INFORMED_PAIRED_BOOTSTRAP_FINAL.csv')); rr=pd.read_csv(os.path.join(R,'08_results/RESIDUAL_ASSOCIATION_BOOTSTRAP.csv')); rp=pd.read_csv(os.path.join(R,'08_results/SHORTCUT_AUDIT_REPLICATE_SENSITIVITY_FINAL.csv'))
fin=ci[['model','observed_M2','CI_low','CI_high']].rename(columns={'observed_M2':'strict_M2_E2','CI_low':'strict_M2_CI_low','CI_high':'strict_M2_CI_high'}).merge(inf[['model','raw_p','Holm_p']],on='model').merge(sm[['model','simple_M2','Delta','CI_low','CI_high']],on='model',suffixes=('','_simple')).merge(rr[['model','rho','CI_low','CI_high']],on='model',suffixes=('','_resid')).merge(snvdf[['model','SNV_informed_M2','Delta','CI_low','CI_high']],on='model',suffixes=('','_snv')).merge(rp,on='model')
fin.to_csv(os.path.join(R,'08_results/FINAL_SHORTCUT_AUDIT_SUMMARY_R4.csv'),index=False)
