import pathlib,csv,json,hashlib
import numpy as np,pandas as pd
R=pathlib.Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"));O=R/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1';B=R/'HALL2025_BENCHMARK_REDEFINITION_GATE1_5_R1';G=R/'PAPER_INTEGRATION_R2_HALL_EXTENSION_20261003/14_HALL_MPRA_PHENOTYPE_CORRECTNESS_RECOVERY_R0'
for d in ['04_site_scores','05_architecture_ranking','06_perturbation_direction','07_sensitivity','08_comparison','09_decisions']:(O/d).mkdir(exist_ok=True)
sites=pd.read_csv(B/'01_benchmark_registry/HALL_FUNCTIONAL_SITE_REGISTRY.csv');pairs=pd.read_csv(B/'03_perturbation_pairs/HALL_MATCHED_PERTURBATION_PAIRS.csv').query("pair_qc=='PASS'")
e=pd.read_csv(G/'MPRA_SITE_LEVEL_AUTHORITY_CANDIDATE_R0.csv');e['site_id']=e.site;e['E']=-e.Rs_candidate
ew=e.groupby(['miRNA','site_id'],as_index=False).E.mean().rename(columns={'E':'E_site'});ec=e.groupby(['miRNA','site_id','cell_line'],as_index=False).E.mean().rename(columns={'E':'E_site'})
rep=e[['miRNA','site_id','cell_line','replicate','E']]
models=[m for m in ['miRBind2','Mimosa','miRBenchCNN_Manakov'] if (O/'03_raw_predictions'/f'{m}_context_predictions.csv').exists()]
raw={m:pd.read_csv(O/'03_raw_predictions'/f'{m}_context_predictions.csv') for m in models}
scs=[];fails=[]
for m,d in raw.items():
 assert len(d)==8620 and d[['miRNA','site_id','context_id']].duplicated().sum()==0
 for (mir,site),g in d.groupby(['miRNA','site_id']):
  good=g.loc[g.status.eq('SUCCESS'),'oriented_score'].dropna();n=len(good)
  scs.append([m,site,mir,n==20,n,good.mean() if n==20 else np.nan,good.median() if n==20 else np.nan,';'.join(g.loc[g.status.ne('SUCCESS'),'failure_reason'].dropna().unique())])
 fails.append([m,len(d),int(d.status.eq('SUCCESS').sum()),int(d.status.ne('SUCCESS').sum()),int(d.groupby(['miRNA','site_id']).status.apply(lambda x:x.eq('SUCCESS').sum()==20).sum())])
sc=pd.DataFrame(scs,columns=['model','site_id','miRNA','primary_scoreable','n_contexts_scored','S_site_mean','S_site_median','failure_reason']).merge(sites[['miRNA','site_id','site_class']],on=['miRNA','site_id']).merge(ew,on=['miRNA','site_id']);sc.to_csv(O/'04_site_scores/HALL_SITE_LEVEL_MODEL_SCORES.csv',index=False)
pd.DataFrame(fails,columns=['model','n_expected_inputs','n_success','n_failed','n_sites_complete_20of20']).to_csv(O/'09_decisions/PREDICTION_FAILURE_SUMMARY.csv',index=False)
def corr(x,y):
 x=np.asarray(x,float);y=np.asarray(y,float);ok=np.isfinite(x)&np.isfinite(y);x=x[ok];y=y[ok]
 if len(x)<3:return np.nan,np.nan
 rx=pd.Series(x).rank(method='average').to_numpy();ry=pd.Series(y).rank(method='average').to_numpy();rho=float(np.corrcoef(rx,ry)[0,1]);a=np.sign(x[:,None]-x[None,:]);b=np.sign(y[:,None]-y[None,:]);ii=np.triu_indices(len(x),1);a=a[ii];b=b[ii];con=((a*b)>0).sum();dis=((a*b)<0).sum();tx=((a==0)&(b!=0)).sum();ty=((a!=0)&(b==0)).sum();den=np.sqrt((con+dis+tx)*(con+dis+ty));return rho,float((con-dis)/den) if den else np.nan
rank=[]
for m in models:
 for agg,col in [('PRIMARY_MEAN','S_site_mean'),('SENSITIVITY_MEDIAN','S_site_median')]:
  for label,ep in [('PRIMARY_FOUR_REPLICATE',ew),('F9_ONLY',ec.query("cell_line=='F9'").drop(columns='cell_line')),('HeLa_ONLY',ec.query("cell_line=='HeLa'").drop(columns='cell_line'))]:
   z=sc.query('model==@m and primary_scoreable').drop(columns='E_site').merge(ep,on=['miRNA','site_id'])
   for mir in ['miR-124','miR-155']:
    for cl in ['ALL','canonical','3prime_only','compound']:
     q=z[z.miRNA.eq(mir)] if cl=='ALL' else z[(z.miRNA.eq(mir))&(z.site_class.eq(cl))];rho,tau=corr(q.E_site,q[col]);rank.append([m,agg,label,mir,cl,len(q),rho,tau])
pd.DataFrame(rank,columns=['model','aggregation','phenotype_variant','miRNA','site_class','n_sites','spearman_rho','kendall_tau_b']).to_csv(O/'05_architecture_ranking/ARCHITECTURE_RANKING_RESULTS.csv',index=False)
rr=rep.merge(pairs[['pair_id','miRNA','site_A']],left_on=['miRNA','site_id'],right_on=['miRNA','site_A']).rename(columns={'E':'EA'})[['pair_id','cell_line','replicate','EA']]
rb=rep.merge(pairs[['pair_id','miRNA','site_B']],left_on=['miRNA','site_id'],right_on=['miRNA','site_B']).rename(columns={'E':'EB'})[['pair_id','cell_line','replicate','EB']]
signs=rr.merge(rb,on=['pair_id','cell_line','replicate']).assign(s=lambda d:np.sign(d.EB-d.EA)).groupby('pair_id').s.agg(lambda z:len(z)==4 and (z!=0).all() and z.nunique()==1)
def pairtable(m,col,ep=ew):
 ss=sc.query('model==@m and primary_scoreable')[['miRNA','site_id',col]]
 x=pairs.merge(ss.rename(columns={'site_id':'site_A',col:'SA'}),on=['miRNA','site_A'],how='left').merge(ss.rename(columns={'site_id':'site_B',col:'SB'}),on=['miRNA','site_B'],how='left')
 x=x.merge(ep.rename(columns={'site_id':'site_A','E_site':'EA'}),on=['miRNA','site_A']).merge(ep.rename(columns={'site_id':'site_B','E_site':'EB'}),on=['miRNA','site_B']);x['DeltaE']=x.EB-x.EA;x['DeltaS']=x.SB-x.SA;x['determinate']=x.pair_id.map(signs).fillna(False);x['experimental_direction']=np.sign(x.DeltaE);x['predicted_direction']=np.sign(x.DeltaS);x['direction_correct']=np.where(x.determinate&x.DeltaS.notna(),x.experimental_direction.eq(x.predicted_direction),np.nan);x.insert(0,'model',m);return x
pr=pd.concat([pairtable(m,'S_site_mean') for m in models],ignore_index=True);pr[['model','pair_id','miRNA','pair_family','site_A','site_B','DeltaE','DeltaS','experimental_direction','predicted_direction','determinate','direction_correct']].to_csv(O/'06_perturbation_direction/PERTURBATION_PAIR_RESULTS.csv',index=False)
allkeys=(sites.miRNA+'|'+sites.site_id).tolist();ind={k:i for i,k in enumerate(allkeys)};pb=pairs.copy();pb['ia']=(pb.miRNA+'|'+pb.site_A).map(ind);pb['ib']=(pb.miRNA+'|'+pb.site_B).map(ind)
rng=np.random.default_rng(26100401);draws=rng.integers(0,len(allkeys),size=(10000,len(allkeys)));counts=np.apply_along_axis(lambda a:np.bincount(a,minlength=len(allkeys)),1,draws).astype(np.int16)
summ=[];bootrows=[]
for fam in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
 bb=pb if fam=='OVERALL' else pb[pb.pair_family.eq(fam)];ids=bb.pair_id.tolist();w=counts[:,bb.ia.to_numpy()]*counts[:,bb.ib.to_numpy()]
 for m in models:
  z=pr[pr.model.eq(m)].set_index('pair_id').loc[ids];ok=(z.determinate&z.direction_correct.notna()).to_numpy();right=z.direction_correct.fillna(False).to_numpy(bool);den=w[:,ok].sum(1);num=w[:,ok&right].sum(1);boot=np.where(den>0,num/den,np.nan);d=z[z.determinate&z.direction_correct.notna()];rho,tau=corr(d.DeltaE,d.DeltaS)
  summ.append([m,fam,len(z),len(set(z.site_A)|set(z.site_B)),len(d),d.direction_correct.mean(),np.nanquantile(boot,.025),np.nanquantile(boot,.975),rho,tau]);bootrows.extend((m,fam,float(v)) for v in boot)
pd.DataFrame(summ,columns=['model','pair_family','n_pairs','n_unique_sites','n_determinate','accuracy','cluster_bootstrap_CI_low','cluster_bootstrap_CI_high','DeltaS_DeltaE_spearman','DeltaS_DeltaE_kendall']).to_csv(O/'06_perturbation_direction/PERTURBATION_CLUSTER_BOOTSTRAP_RESULTS.csv',index=False)
pd.DataFrame(bootrows,columns=['model','pair_family','accuracy_bootstrap']).to_csv(O/'06_perturbation_direction/PERTURBATION_CLUSTER_BOOTSTRAP_DRAWS.csv',index=False)
cell=[];agg=[]
for m in models:
 for cl in ['F9','HeLa']:
  q=pairtable(m,'S_site_mean',ec[ec.cell_line.eq(cl)].drop(columns='cell_line'));d=q[q.determinate&q.direction_correct.notna()]
  for f in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
   y=d if f=='OVERALL' else d[d.pair_family.eq(f)];cell.append([m,cl,'PERTURBATION_DIRECTION',f,len(y),y.direction_correct.mean()])
 for col,label in [('S_site_mean','MEAN_PRIMARY'),('S_site_median','MEDIAN_SENSITIVITY')]:
  q=pairtable(m,col);d=q[q.determinate&q.direction_correct.notna()]
  for f in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','OVERALL']:
   y=d if f=='OVERALL' else d[d.pair_family.eq(f)];agg.append([m,label,'PERTURBATION_DIRECTION',f,len(y),y.direction_correct.mean()])
pd.DataFrame(cell,columns=['model','cell_line','analysis','cohort','n','value']).to_csv(O/'07_sensitivity/CELL_LINE_SENSITIVITY_RESULTS.csv',index=False)
pd.DataFrame(agg,columns=['model','aggregation','analysis','cohort','n','value']).to_csv(O/'07_sensitivity/CONTEXT_AGGREGATION_SENSITIVITY.csv',index=False)
print(json.dumps({'models':models,'complete_sites':sc.groupby('model').primary_scoreable.sum().to_dict(),'determinate':pr.groupby('model').determinate.sum().to_dict()},indent=2))
