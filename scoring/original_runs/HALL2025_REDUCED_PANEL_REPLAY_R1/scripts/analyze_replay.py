from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

ROOT=Path(__file__).resolve().parents[2]; OUT=Path(__file__).resolve().parents[1]
BENCH=ROOT/'HALL2025_BENCHMARK_REDEFINITION_GATE1_5_R1'; G0=ROOT/'PAPER_INTEGRATION_R2_HALL_EXTENSION_20261003/14_HALL_MPRA_PHENOTYPE_CORRECTNESS_RECOVERY_R0'
for d in ['02_site_scores','03_architecture_ranking','04_perturbation_direction','05_stratified','06_failures','07_figures','08_decisions']:(OUT/d).mkdir(parents=True,exist_ok=True)
sites=pd.read_csv(BENCH/'01_benchmark_registry/HALL_FUNCTIONAL_SITE_REGISTRY.csv')
pairs=pd.read_csv(BENCH/'03_perturbation_pairs/HALL_MATCHED_PERTURBATION_PAIRS.csv').query("pair_qc=='PASS'")
e=pd.read_csv(G0/'MPRA_SITE_LEVEL_AUTHORITY_CANDIDATE_R0.csv');e['site_id']=e.site;e['E']=-e.Rs_candidate
ew=e.groupby(['miRNA','site_id'],as_index=False).E.mean().rename(columns={'E':'E_site'})
ec=e.groupby(['miRNA','site_id','cell_line'],as_index=False).E.mean().rename(columns={'E':'E_site'})
rep=e[['miRNA','site_id','cell_line','replicate','E']]
models=['RNAduplex','RNAhybrid','miRanda']; raw={m:pd.read_csv(OUT/'01_raw_predictions'/f'{m}_context_predictions.csv') for m in models}
scores=[]; failures=[]
for m,d in raw.items():
 for (mir,site),g in d.groupby(['miRNA','site_id']):
  good=g.loc[g.status.eq('SUCCESS'),'oriented_score'].dropna();n=len(good)
  scores.append([m,site,mir,n==20,n,good.mean() if n==20 else np.nan,good.median() if n==20 else np.nan,good.mean() if n else np.nan,';'.join(g.loc[g.status.ne('SUCCESS'),'failure_reason'].dropna().unique())])
 failures.append([m,len(d),int(d.status.eq('SUCCESS').sum()),int(d.status.ne('SUCCESS').sum()),int(d.groupby(['miRNA','site_id']).status.apply(lambda x:x.eq('SUCCESS').sum()==20).sum())])
sc=pd.DataFrame(scores,columns=['model','site_id','miRNA','primary_scoreable','n_contexts_scored','S_site_mean','S_site_median','AVAILABLE_CONTEXT_MEAN','failure_reason']).merge(sites[['miRNA','site_id','site_class']],on=['miRNA','site_id']).merge(ew,on=['miRNA','site_id'])
sc=sc[['model','site_id','miRNA','site_class','E_site','S_site_mean','S_site_median','n_contexts_scored','primary_scoreable','failure_reason','AVAILABLE_CONTEXT_MEAN']]
sc.to_csv(OUT/'02_site_scores/HALL_SITE_LEVEL_MODEL_SCORES.csv',index=False)
pd.DataFrame(failures,columns=['model','n_expected_inputs','n_success','n_failed','n_sites_complete_20of20']).to_csv(OUT/'06_failures/PREDICTION_FAILURE_SUMMARY.csv',index=False)
def corr(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);keep=np.isfinite(x)&np.isfinite(y);x=x[keep];y=y[keep]
    if len(x)<3:return (np.nan,np.nan)
    rx=pd.Series(x).rank(method='average').to_numpy();ry=pd.Series(y).rank(method='average').to_numpy()
    rho=float(np.corrcoef(rx,ry)[0,1])
    con=dis=tx=ty=0
    for i in range(len(x)-1):
        a=np.sign(x[i+1:]-x[i]);b=np.sign(y[i+1:]-y[i]);con+=int(((a*b)>0).sum());dis+=int(((a*b)<0).sum());tx+=int(((a==0)&(b!=0)).sum());ty+=int(((a!=0)&(b==0)).sum())
    den=np.sqrt((con+dis+tx)*(con+dis+ty));tau=(con-dis)/den if den else np.nan
    return rho,tau
rank=[]
for m in models:
 for agg,col in [('PRIMARY_MEAN','S_site_mean'),('SENSITIVITY_MEDIAN','S_site_median')]:
  for label,ep in [('PRIMARY_FOUR_REPLICATE',ew),('F9_ONLY',ec.query("cell_line=='F9'")),('HeLa_ONLY',ec.query("cell_line=='HeLa'"))]:
   z=sc.query('model==@m and primary_scoreable').drop(columns='E_site').merge(ep,on=['miRNA','site_id'])
   for mir in ['miR-124','miR-155']:
    for cl in ['ALL','canonical','3prime_only','compound']:
     q=z[z.miRNA.eq(mir)] if cl=='ALL' else z[(z.miRNA.eq(mir))&(z.site_class.eq(cl))];a,b=corr(q.E_site,q[col]);rank.append([m,agg,label,mir,cl,len(q),a,b])
ranking=pd.DataFrame(rank,columns=['model','aggregation','phenotype_variant','miRNA','site_class','n_sites','spearman_rho','kendall_tau_b']);ranking.to_csv(OUT/'03_architecture_ranking/ARCHITECTURE_RANKING_RESULTS.csv',index=False)
def pairtable(m,score_col,ep=ew):
 x=pairs.merge(sc.query('model==@m and primary_scoreable')[['miRNA','site_id',score_col]].rename(columns={'site_id':'site_A',score_col:'SA'}),on=['miRNA','site_A'],how='left').merge(sc.query('model==@m and primary_scoreable')[['miRNA','site_id',score_col]].rename(columns={'site_id':'site_B',score_col:'SB'}),on=['miRNA','site_B'],how='left')
 x=x.merge(ep.rename(columns={'site_id':'site_A','E_site':'EA'}),on=['miRNA','site_A']).merge(ep.rename(columns={'site_id':'site_B','E_site':'EB'}),on=['miRNA','site_B'])
 x['DeltaE']=x.EB-x.EA;x['DeltaS']=x.SB-x.SA
 rr=rep.merge(pairs[['pair_id','miRNA','site_A']],left_on=['miRNA','site_id'],right_on=['miRNA','site_A']).rename(columns={'E':'EA'})[['pair_id','cell_line','replicate','EA']]
 rb=rep.merge(pairs[['pair_id','miRNA','site_B']],left_on=['miRNA','site_id'],right_on=['miRNA','site_B']).rename(columns={'E':'EB'})[['pair_id','cell_line','replicate','EB']]
 signs=rr.merge(rb,on=['pair_id','cell_line','replicate']).assign(s=lambda d:np.sign(d.EB-d.EA)).groupby('pair_id').s.agg(lambda z:len(z)==4 and (z!=0).all() and z.nunique()==1)
 x['determinate']=x.pair_id.map(signs).fillna(False);x['experimental_direction']=np.sign(x.DeltaE);x['predicted_direction']=np.sign(x.DeltaS)
 x['direction_correct']=np.where(x.determinate & x.DeltaS.notna(),x.experimental_direction.eq(x.predicted_direction),np.nan);x.insert(0,'model',m);return x
pr=pd.concat([pairtable(m,'S_site_mean') for m in models],ignore_index=True)
pr[['model','pair_id','miRNA','pair_family','site_A','site_B','DeltaE','DeltaS','experimental_direction','predicted_direction','determinate','direction_correct']].to_csv(OUT/'04_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv',index=False)
# Dependency-aware site bootstrap: resample unique sites and include pair weights only when both endpoints appear.
allkeys=(sites.miRNA+'|'+sites.site_id).tolist();ind={k:i for i,k in enumerate(allkeys)}; pb=pairs.copy();pb['ia']=(pb.miRNA+'|'+pb.site_A).map(ind);pb['ib']=(pb.miRNA+'|'+pb.site_B).map(ind)
rng=np.random.default_rng(26100401);B=10000; draws=rng.integers(0,len(allkeys),size=(B,len(allkeys)));counts=np.apply_along_axis(lambda a:np.bincount(a,minlength=len(allkeys)),1,draws).astype(np.int16)
summary=[];bd=[]
for fam in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE']:
 ids=pb[pb.pair_family.eq(fam)].pair_id.tolist();bb=pb[pb.pair_family.eq(fam)];w=counts[:,bb.ia.to_numpy()]*counts[:,bb.ib.to_numpy()]
 for m in models:
  z=pr[(pr.model==m)&pr.pair_id.isin(ids)].set_index('pair_id').loc[ids];ok=(z.determinate&z.direction_correct.notna()).to_numpy();right=(z.direction_correct.fillna(False)).to_numpy(bool)
  den=w[:,ok].sum(1);num=w[:,ok&right].sum(1);boot=np.where(den>0,num/den,np.nan)
  d=z[z.determinate&z.direction_correct.notna()];rho,tau=corr(d.DeltaE,d.DeltaS)
  summary.append([m,fam,len(z),len(set(z.site_A)|set(z.site_B)),len(d),d.direction_correct.mean(),np.nanquantile(boot,.025),np.nanquantile(boot,.975),rho,tau]);bd.extend([[m,fam,v] for v in boot])
# overall is point estimate plus explicit site-cluster bootstrap using all pairs
bb=pb;w=counts[:,bb.ia.to_numpy()]*counts[:,bb.ib.to_numpy()]
for m in models:
 z=pr[pr.model.eq(m)].set_index('pair_id').loc[bb.pair_id];ok=(z.determinate&z.direction_correct.notna()).to_numpy();right=z.direction_correct.fillna(False).to_numpy(bool);den=w[:,ok].sum(1);num=w[:,ok&right].sum(1);boot=np.where(den>0,num/den,np.nan);d=z[z.determinate&z.direction_correct.notna()];rho,tau=corr(d.DeltaE,d.DeltaS);summary.append([m,'OVERALL',len(z),len(set(z.site_A)|set(z.site_B)),len(d),d.direction_correct.mean(),np.nanquantile(boot,.025),np.nanquantile(boot,.975),rho,tau]);bd.extend([[m,'OVERALL',v] for v in boot])
pd.DataFrame(summary,columns=['model','pair_family','n_pairs','n_unique_sites','n_determinate','accuracy','cluster_bootstrap_CI_low','cluster_bootstrap_CI_high','DeltaS_DeltaE_spearman','DeltaS_DeltaE_kendall']).to_csv(OUT/'04_perturbation_direction/PERTURBATION_CLUSTER_BOOTSTRAP_RESULTS.csv',index=False)
pd.DataFrame(bd,columns=['model','pair_family','accuracy_bootstrap']).to_csv(OUT/'04_perturbation_direction/PERTURBATION_CLUSTER_BOOTSTRAP_DRAWS.csv',index=False)
# Sensitivities
cell=[];agg=[]
for m in models:
 for cl in ['F9','HeLa']:
  q=pairtable(m,'S_site_mean',ec[ec.cell_line.eq(cl)]);d=q[q.determinate&q.direction_correct.notna()]
  for f in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
   y=d if f=='OVERALL' else d[d.pair_family.eq(f)];cell.append([m,cl,'PERTURBATION_DIRECTION',f,len(y),y.direction_correct.mean()])
 for col,label in [('S_site_mean','MEAN_PRIMARY'),('S_site_median','MEDIAN_SENSITIVITY')]:
  q=pairtable(m,col);d=q[q.determinate&q.direction_correct.notna()]
  for f in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
   y=d if f=='OVERALL' else d[d.pair_family.eq(f)];agg.append([m,label,'PERTURBATION_DIRECTION',f,len(y),y.direction_correct.mean()])
pd.DataFrame(cell,columns=['model','cell_line','analysis','cohort','n','value']).to_csv(OUT/'05_stratified/CELL_LINE_SENSITIVITY_RESULTS.csv',index=False)
pd.DataFrame(agg,columns=['model','aggregation','analysis','cohort','n','value']).to_csv(OUT/'05_stratified/CONTEXT_AGGREGATION_SENSITIVITY.csv',index=False)
# paired differences on shared determinate pairs
dd=[]
for f in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
 z=pr if f=='OVERALL' else pr[pr.pair_family.eq(f)];w=z.pivot(index='pair_id',columns='model',values='direction_correct').dropna()
 for a,b in [('RNAduplex','RNAhybrid'),('RNAduplex','miRanda'),('RNAhybrid','miRanda')]:dd.append([f,a,b,len(w),w[a].mean()-w[b].mean()])
pd.DataFrame(dd,columns=['pair_family','model_A','model_B','shared_determinate_pair_count','accuracy_difference_A_minus_B']).to_csv(OUT/'MODEL_PAIRED_DIFFERENCES.csv',index=False)
# Compact rendered figure panels; numeric data are retained in the accompanying CSV tables.
def card(name,title,lines):
 im=Image.new('RGB',(1500,900),'white');d=ImageDraw.Draw(im);d.text((50,40),title,fill='black');y=110
 for line in lines:d.text((50,y),line,fill='black');y+=42
 im.save(OUT/'07_figures'/name)
ss=pd.read_csv(OUT/'04_perturbation_direction/PERTURBATION_CLUSTER_BOOTSTRAP_RESULTS.csv');fs=['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE']
card('Figure1_architecture_ranking.png','Figure 1. Architecture ranking',['E versus mean oriented score; detailed values: ARCHITECTURE_RANKING_RESULTS.csv']+[f'{m}: '+', '.join(f'{mir} rho={ranking[(ranking.model==m)&(ranking.aggregation=="PRIMARY_MEAN")&(ranking.phenotype_variant=="PRIMARY_FOUR_REPLICATE")&(ranking.miRNA==mir)&(ranking.site_class=="ALL")].spearman_rho.iloc[0]:.3f}' for mir in ['miR-124','miR-155']) for m in models])
fig2=[]
for m in models:
 fig2.append(m+': '+', '.join(f+'='+format(ss[(ss['model']==m)&(ss['pair_family']==f)]['accuracy'].iloc[0],'.3f') for f in fs))
card('Figure2_perturbation_accuracy.png','Figure 2. Perturbation direction accuracy',fig2)
card('Figure3_deltaE_deltaS.png','Figure 3. DeltaE versus DeltaS',['RNAduplex pair-family correlations are in PERTURBATION_CLUSTER_BOOTSTRAP_RESULTS.csv','Pair observations share sites and backgrounds.'])
card('Figure4_cell_line_sensitivity.png','Figure 4. Cell-line sensitivity',['F9 and HeLa direction summaries: CELL_LINE_SENSITIVITY_RESULTS.csv'])
card('Figure5_context_aggregation_sensitivity.png','Figure 5. Mean versus median aggregation sensitivity',['Primary mean and median sensitivity summaries: CONTEXT_AGGREGATION_SENSITIVITY.csv'])
(OUT/'07_figures/FIGURE_CAPTIONS.md').write_text('Pair points share sites and backgrounds; visual density and raw pair count are not treated as independent biological replication. Confidence intervals use site-level cluster bootstrap (B=10,000; seed=26100401).\n')
state='REDUCED_PANEL_REPLAY_COMPLETE' if all(d.status.eq('SUCCESS').all() for d in raw.values()) else 'REDUCED_PANEL_REPLAY_PARTIAL'
(OUT/'08_decisions/REPLAY_DECISION.md').write_text(f'REPLAY_STATUS = {state}\nPREDICTOR_UNIVERSE = 8620 contexts/model\n')
print(json.dumps({'state':state,'complete_sites':sc.groupby('model').primary_scoreable.sum().to_dict(),'pairs_determinate':pr.groupby('model').determinate.sum().to_dict()},indent=2))
