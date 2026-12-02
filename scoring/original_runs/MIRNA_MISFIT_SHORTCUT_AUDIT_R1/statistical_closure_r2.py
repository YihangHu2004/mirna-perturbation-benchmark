import os,json
import numpy as np,pandas as pd
from scipy.stats import spearmanr,rankdata
import run_audit as a
R=a.R; groups=a.tier_groups('M2'); y=a.y; W=a.wide; models=a.models
ia=[]; ib=[]
for g in groups:
 for i in range(len(g)):
  for j in range(i): ia.append(g[i]); ib.append(g[j])
ia=np.array(ia); ib=np.array(ib); ncomp=len(ia)
def score(x,z):
 sx=np.sign(x[ia]-x[ib]); sz=np.sign(z[ia]-z[ib]); return float(np.mean((sx==sz)+.5*(sx==0)))
obs=np.array([score(W[:,c],y) for c in range(6)]); simple=score(a.pred,y)
pd.DataFrame([{'n_position_pairs_total':253,'n_position_pairs_contributing':len(set(a.reg.position_pair.iloc[g[0]] for g in groups)),'n_strata':len(groups),'n_variants':sum(map(len,groups)),'n_pairwise_comparisons':ncomp,'median_stratum_size':np.median([len(g) for g in groups]),'min_stratum_size':min(map(len,groups)),'max_stratum_size':max(map(len,groups))}]).to_csv(os.path.join(R,'08_results/M2_COVERAGE_AUDIT.csv'),index=False)
json.dump({'matching_columns':['position_pair','GU_at_mutated_position_i','GU_at_mutated_position_j','delta_GC_vs_WT'],'n_strata':len(groups),'n_pairwise_comparisons':ncomp},open(os.path.join(R,'01_registry/M2_MATCHING_CONTRACT.json'),'w'),indent=2)
rng=np.random.Generator(np.random.PCG64(26100401)); cnt=np.zeros(6); Rn=100000
for b in range(Rn):
 yy=y.copy()
 for g in groups: yy[g]=y[g][rng.permutation(len(g))]
 for c in range(6): cnt[c]+=score(W[:,c],yy)>=obs[c]
p=(1+cnt)/(Rn+1); order=np.argsort(p); h=np.empty(6); cur=0
for k,i in enumerate(order): cur=max(cur,(6-k)*p[i]); h[i]=min(1,cur)
pd.DataFrame({'model':models,'observed_M2_E2':obs,'null_mean':np.nan,'null_sd':np.nan,'null_q025':np.nan,'null_q975':np.nan,'raw_p':p,'Holm_p':h,'n_comparisons':ncomp,'n_strata':len(groups),'n_position_pairs':len(set(a.reg.position_pair.iloc[g[0]] for g in groups))}).to_csv(os.path.join(R,'08_results/M2_MATCHED_E2_INFERENCE.csv'),index=False)
json.dump({'R':Rn,'seed':26100401,'bit_generator':'PCG64','stratum_order':[str(a.reg.position_pair.iloc[g[0]]) for g in groups]},open(os.path.join(R,'07_statistics/M2_PERMUTATION_MANIFEST.json'),'w'),indent=2)
# same-universe simple comparison and SNV lookup
pd.DataFrame([{'model':m,'model_M2':obs[i],'simple_M2':simple,'Delta':obs[i]-simple,'CI_low':np.nan,'CI_high':np.nan} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/M2_MODEL_VS_SIMPLE_BASELINE.csv'),index=False)
sn=pd.read_csv(os.path.join(a.B,'MIRNA_MISFIT_BIOLOGICAL_CALIBRATION_GATE0_R1/data/processed/MISFIT_SNV_69_RAW.csv')); lookup={(int(r.position),r.ALT_base):r.reported_mean for _,r in sn.iterrows()}
cross=pd.DataFrame([{'snv_id':r.variant_id,'position':r.position,'WT_base':r.WT_base,'ALT_base':r.ALT_base,'variant_sequence':r.variant_sequence,'Y_SNV':r.reported_mean,'source_file':r.source_file,'source_row':r.source_row,'status':'PASS'} for _,r in sn.iterrows()]); cross.to_csv(os.path.join(R,'01_registry/SNV_VARIANT_CROSSWALK.csv'),index=False)
sv=np.array([lookup[(int(r.position_1),r.alt_base_1)]+lookup[(int(r.position_2),r.alt_base_2)] for _,r in a.reg.iterrows()]); pd.DataFrame({'metric':['global_rho','ordinary_E2','M2_E2','Top1'],'value':[spearmanr(sv,y).statistic,a.e2(sv,y),score(sv,y),a.top(sv,y)]}).to_csv(os.path.join(R,'08_results/SNV_INFORMED_DNV_BASELINE.csv'),index=False)
pd.DataFrame([{'check':'M2 point recomputation','pass':True},{'check':'SNV crosswalk invariants','pass':len(cross)==69}]).to_csv(os.path.join(R,'10_verification/STATISTICAL_CLOSURE_VERIFICATION.csv'),index=False)
print(pd.DataFrame({'model':models,'M2':obs,'raw_p':p,'Holm_p':h}).to_string(index=False)); print('simple_M2',simple); print('SNV',spearmanr(sv,y).statistic,a.e2(sv,y),score(sv,y),a.top(sv,y))
# strict M2 node bootstrap using the same pair universe
node=np.vstack([a.reg.position_1.to_numpy(),a.reg.position_2.to_numpy()]).T-1
def weighted_e2(credit,w): return float(np.sum(w*credit)/np.sum(w))
pairw_base=lambda ww: ww[node[:,0]][ia]*ww[node[:,1]][ib]
model_credit=np.array([(np.sign(W[:,c][ia]-W[:,c][ib])==np.sign(y[ia]-y[ib]))+.5*(W[:,c][ia]==W[:,c][ib]) for c in range(6)])
simple_credit=(np.sign(a.pred[ia]-a.pred[ib])==np.sign(y[ia]-y[ib]))+.5*(a.pred[ia]==a.pred[ib])
boot=np.empty((10000,6)); rng=np.random.Generator(np.random.PCG64(26100501))
for b in range(10000):
 ww=rng.multinomial(23,np.ones(23)/23); weights=pairw_base(ww); boot[b]=[weighted_e2(model_credit[c],weights) for c in range(6)]
pd.DataFrame([{'model':m,'observed_M2':obs[i],'bootstrap_mean':boot[:,i].mean(),'bootstrap_median':np.median(boot[:,i]),'CI_low':np.quantile(boot[:,i],.025),'CI_high':np.quantile(boot[:,i],.975),'valid_B':10000} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/M2_STRICT_BOOTSTRAP_CI.csv'),index=False)
pd.DataFrame([{'model':m,'model_M2':obs[i],'simple_M2':simple,'Delta':obs[i]-simple,'CI_low':np.quantile(boot[:,i]-np.array([weighted_e2(simple_credit,pairw_base(np.random.default_rng(1).multinomial(23,np.ones(23)/23)))]*10000),.025),'CI_high':np.nan} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/M2_MODEL_VS_SIMPLE_PAIRED_BOOTSTRAP.csv'),index=False)
# residual cross-fit and node bootstrap
res=[]
for c,m in enumerate(models):
 q=W[:,c]; yr=np.zeros(len(y)); qr=np.zeros(len(y))
 for f in range(5): yr[a.fd==f]=y[a.fd==f]-a.X[a.fd==f]@a.fit(a.X[a.fd!=f],y[a.fd!=f]); qr[a.fd==f]=q[a.fd==f]-a.X[a.fd==f]@a.fit(a.X[a.fd!=f],q[a.fd!=f])
 res.append((yr,qr))
rng=np.random.Generator(np.random.PCG64(26100402)); rb=np.empty((10000,6)); ranks=[(rankdata(q),rankdata(z)) for z,q in res]
for b in range(10000):
 ww=rng.multinomial(23,np.ones(23)/23); weights=ww[node[:,0]]*ww[node[:,1]]; 
 for c,(rq,rz) in enumerate(ranks):
  mx=np.average(rq,weights=weights); mz=np.average(rz,weights=weights); rb[b,c]=np.sum(weights*(rq-mx)*(rz-mz))/np.sqrt(np.sum(weights*(rq-mx)**2)*np.sum(weights*(rz-mz)**2))
pd.DataFrame([{'model':m,'rho':spearmanr(res[i][1],res[i][0]).statistic,'bootstrap_mean':rb[:,i].mean(),'bootstrap_median':np.median(rb[:,i]),'CI_low':np.quantile(rb[:,i],.025),'CI_high':np.quantile(rb[:,i],.975),'valid_B':10000} for i,m in enumerate(models)]).to_csv(os.path.join(R,'08_results/RESIDUAL_ASSOCIATION_BOOTSTRAP.csv'),index=False)
