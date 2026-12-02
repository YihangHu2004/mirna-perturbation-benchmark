import os,json
import numpy as np,pandas as pd
import run_audit as a
R=a.R; F=a.F; reg=a.reg; groups=a.tier_groups('M2')
sizes=[len(g) for g in groups]
cov={'n_position_pairs_total':253,'n_position_pairs_contributing':len(set(reg.position_pair.iloc[g[0]] for g in groups)),'n_strata':len(groups),'n_variants':sum(sizes),'n_pairwise_comparisons':sum(s*(s-1)//2 for s in sizes),'median_stratum_size':float(np.median(sizes)),'min_stratum_size':min(sizes),'max_stratum_size':max(sizes),'ordinary_comparison_count':253*36}
mem=[]
for gi,g in enumerate(groups):
 for i in g: mem.append({'variant_id':reg.variant_id.iloc[i],'M2_stratum':f'S{gi:04d}'})
pd.DataFrame(mem).to_csv(os.path.join(R,'10_verification/M2_STRATUM_MEMBERSHIP_AUDIT.csv'),index=False)
pd.DataFrame([cov]).to_csv(os.path.join(R,'08_results/M2_COVERAGE_AUDIT_CORRECTED.csv'),index=False)
pp=reg.position_pair.iloc[0]; ix=reg.index[reg.position_pair==pp]; ex=[]
for i in ix:
 r=F.loc[i]; pos=tuple(np.where(r[[f'mut_pos_{p}' for p in range(1,24)]].to_numpy()==1)[0]+1)
 ex.append({'position_pair':pp,'variant_id':reg.variant_id.iloc[i],'ALT1':reg.alt_base_1.iloc[i],'ALT2':reg.alt_base_2.iloc[i],'GU_i':int(r[f'GU_at_pos_{pos[0]}']),'GU_j':int(r[f'GU_at_pos_{pos[1]}']),'delta_GC':int(r.delta_GC_vs_WT),'M2_stratum':str((pp,int(r[f'GU_at_pos_{pos[0]}']),int(r[f'GU_at_pos_{pos[1]}']),int(r.delta_GC_vs_WT)))})
pd.DataFrame(ex).to_csv(os.path.join(R,'10_verification/M2_EXAMPLE_P1_P23_STRATA.csv'),index=False)
def scalar(x,z):
 v=n=0
 for g in groups:
  for ii in range(len(g)):
   for jj in range(ii):
    sx=np.sign(x[g[ii]]-x[g[jj]]); sz=np.sign(z[g[ii]]-z[g[jj]]); v+=(sx==sz)+.5*(sx==0); n+=1
 return v/n
out=[]
for c,m in enumerate(a.models): out.append({'model':m,'ordinary_E2_scalar':a.e2(a.wide[:,c],a.y),'M2_E2_scalar':scalar(a.wide[:,c],a.y),'n_M2_comparisons':cov['n_pairwise_comparisons']})
out.append({'model':'simple_baseline','ordinary_E2_scalar':a.e2(a.pred,a.y),'M2_E2_scalar':scalar(a.pred,a.y),'n_M2_comparisons':cov['n_pairwise_comparisons']})
pd.DataFrame(out).to_csv(os.path.join(R,'10_verification/M2_SCALAR_RECOMPUTATION.csv'),index=False)
json.dump({'status':'M2_LOGIC_AUDIT_CORRECTED','key_definition':'position_pair + GU_i + GU_j + delta_GC','singleton_strata_excluded':True,'coverage':cov},open(os.path.join(R,'08_results/M2_LOGIC_AUDIT_REPORT.json'),'w'),indent=2)
print(pd.DataFrame([cov]).to_string(index=False)); print(pd.DataFrame(out).to_string(index=False))
