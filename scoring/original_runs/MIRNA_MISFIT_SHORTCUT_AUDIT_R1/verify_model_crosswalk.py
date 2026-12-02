import os, pandas as pd, numpy as np
from scipy.stats import spearmanr
R=os.path.dirname(os.path.abspath(__file__)); B=os.path.dirname(R)
reg=pd.read_csv(os.path.join(B,'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv')); reg['position_pair']=reg.position_pair_id
s=pd.read_csv(os.path.join(B,'MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/03_dnv_scores/frozen/DNV_SCORE_MATRIX_FROZEN.csv')).set_index('variant_id')
a=pd.read_csv(os.path.join(B,'MIRNA_SIX_MODEL_AUTHORITY_CLEANUP_AND_DNV_FULL_RUN_R1/04_statistics/common_estimand/COMMON_E2_CURRENT.csv')).set_index('model')
models=['RNAduplex','RNAhybrid','miRanda','miRBenchCNN_Manakov','miRBind2','Mimosa']; rows=[]
for i,m in enumerate(models):
 x=-s.loc[reg.variant_id,m].to_numpy(); y=reg.Y_mean.to_numpy(); n=v=0
 for z in reg.groupby('position_pair').groups.values():
  z=np.array(z)
  for p in range(len(z)):
   for q in range(p): n+=1; v+=(np.sign(x[z[p]]-x[z[q]])==np.sign(y[z[p]]-y[z[q]]))+.5*(x[z[p]]==x[z[q]])
 e=v/n; auth=float(a.loc[m,'observed_common']); rows.append({'model':m,'source_score_column':m,'matrix_column_index':i,'ordinary_E2_recomputed':e,'authority_E2':auth,'difference':e-auth,'PASS':abs(e-auth)<=1e-12})
pd.DataFrame(rows).to_csv(os.path.join(R,'01_registry/MODEL_COLUMN_CROSSWALK.csv'),index=False); print(pd.DataFrame(rows).to_string(index=False))
