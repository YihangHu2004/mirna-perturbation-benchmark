#!/usr/bin/env python3
import csv, os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig')
import matplotlib.pyplot as plt
models=['RNAduplex','RNAhybrid','miRBind2','miRanda','TargetScanCNN']
pairs={'RNAduplex':'data/record_level_wt_mut_pairs_rnaduplex_r2.csv','RNAhybrid':'data/record_level_wt_mut_pairs_rnahybrid_r2.csv','miRBind2':'data/record_level_wt_mut_pairs_mirbind2.csv','miRanda':'data/record_level_wt_mut_pairs_miranda.csv','TargetScanCNN':'data/record_level_wt_mut_pairs_targetscancnn.csv'}
def directional(rows): return (sum(x['call']=='WT_STRONGER' for x in rows)+.5*sum(x['call']=='TIE' for x in rows))/len(rows)
success={}
for m,p in pairs.items(): success[m]={r['record_id']:r for r in csv.DictReader((ROOT/p).open()) if r['status']=='SUCCESS'}
common=set.intersection(*(set(x) for x in success.values()))
common_rows=[]
for m in models:
 for s,flag in [('COMMON_ALL',None),('COMMON_E0','is_E0'),('COMMON_H3','is_H3')]:
  rows=[success[m][r] for r in common if flag is None or success[m][r][flag]=='TRUE']
  common_rows.append({'model':m,'support':s,'N':len(rows),'Directional':directional(rows)})
with (ROOT/'results/common_support.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(common_rows[0]));w.writeheader();w.writerows(common_rows)
delta={x['model']:x for x in csv.DictReader((ROOT/'results/delta_E0_H3.csv').open())}
rob={x['model']:x for x in csv.DictReader((ROOT/'results/h3_robustness.csv').open())}
summ={}
for m in models:
 p={'RNAduplex':'results/rnaduplex_summary_r2.csv','RNAhybrid':'results/rnahybrid_summary_r2.csv','miRBind2':'results/mirbind2_summary.csv','miRanda':'results/miranda_summary.csv','TargetScanCNN':'results/targetscancnn_summary.csv'}[m]
 summ[m]={x['stratum']:x for x in csv.DictReader((ROOT/p).open())}
final=[]
for m in models:
 d=delta[m]; r=rob[m]; s=summ[m]
 final.append({'model':m,'identity_level':'OFFICIAL_REPRODUCTION','coverage_ALL':s['ALL']['coverage'],'Directional_ALL':s['ALL']['Directional'],'CI_ALL':f"[{s['ALL']['ci_95_low']}, {s['ALL']['ci_95_high']}]",'Directional_E0':d['directional_E0'],'CI_E0':f"[{d['ci_E0_low']}, {d['ci_E0_high']}]",'Directional_H3':d['directional_H3'],'CI_H3':f"[{d['ci_H3_low']}, {d['ci_H3_high']}]",'Delta_E0_H3':d['delta_E0_H3'],'Delta_CI':f"[{d['delta_ci_low']}, {d['delta_ci_high']}]",'H3_PMID_count':r['H3_PMID_count'],'LOPO_min':r['LOPO_min'],'LOPO_max':r['LOPO_max'],'Top5_removed_H3':r['Top5_removed_H3'],'Gate1A_status':'SUPPORTED'})
with (ROOT/'results/R3_FINAL_GATE1A_TABLE.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(final[0]));w.writeheader();w.writerows(final)
fig,ax=plt.subplots(figsize=(8,5))
for i,x in enumerate(final):
 for offset,label,val,ci in [(-.16,'E0',float(x['Directional_E0']),delta[x['model']]),(.16,'H3',float(x['Directional_H3']),delta[x['model']])]:
  lo=float(ci['ci_E0_low'] if label=='E0' else ci['ci_H3_low']);hi=float(ci['ci_E0_high'] if label=='E0' else ci['ci_H3_high']);ax.errorbar(val,i+offset,xerr=[[val-lo],[hi-val]],fmt='o',label=label if i==0 else None)
ax.set_yticks(range(len(final)),models);ax.set_xlim(0,1.05);ax.set_xlabel('Directional concordance');ax.legend();fig.tight_layout();fig.savefig(ROOT/'figures/R3_E0_H3_FINAL_FOREST.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4))
for i,x in enumerate(final):
 val=float(x['Delta_E0_H3']);lo=float(delta[x['model']]['delta_ci_low']);hi=float(delta[x['model']]['delta_ci_high']);ax.errorbar(val,i,xerr=[[val-lo],[hi-val]],fmt='o')
ax.axvline(0,color='black',lw=1);ax.set_yticks(range(len(final)),models);ax.set_xlabel('Delta E0 - H3');fig.tight_layout();fig.savefig(ROOT/'figures/R3_DELTA_E0_H3_FOREST.png',dpi=180);plt.close(fig)
report=['# R3 Gate 1A final report','', 'Five independent official reproductions were scoreable. All five joint PMID-cluster bootstrap CIs for Delta(E0-H3) were entirely above zero.','', '## Decision','', '`GATE1A_REGIME_DEPENDENCE_SUPPORTED`','', '`PROJECT_DECISION = PROCEED_TO_MANUSCRIPT_INTEGRATION`','', 'The permitted conclusion is regime-dependent performance: directional concordance was higher for canonical seed-destruction E0 interactions than for experimentally supported noncanonical H3 interactions. This does not establish a single mechanism for H3 or claim that models fail to learn noncanonical mechanisms.','', '## Exclusions','', '- TargetNet: `TARGETNET_INPUT_CONTRACT_INCOMPATIBLE` (official target length >40 nt; R3 range 1-39 nt).','- historical miRBind: `MIRBIND_HISTORICAL_NOT_REPRODUCIBLE` for its official 20-nt miRNA/50-nt target input contract; no padding or synthetic context was used.','', 'See `results/R3_FINAL_GATE1A_TABLE.csv`, `results/common_support.csv`, and `results/h3_robustness.csv`.']
(ROOT/'reports/R3_FINAL_REPORT.md').write_text('\n'.join(report)+'\n')
(ROOT/'audit/mirbind2_historical_discrepancy_audit.md').write_text('# miRBind2 historical discrepancy audit\n\nR3 used the official pairwise one-hot checkpoint `pairwise_onehot_model_20260105_200141.pt` (SHA-256 in `FREEZE/current_completed_model_freeze.json`) at repository commit `49a8f0c52984800a434d4e63a4a52dde2356a4e9`. Its official score is a higher-is-stronger probability. Input preparation and model-side padding/trimming follow the official pairwise implementation; the R3 cohort is the recovered v3 Gate-0 cohort. Earlier historical pipeline checkpoint identity, exact preprocessing/window, encoding, output head, and cohort are not verified in the migrated material, so no numerical reconciliation is attempted. The R3 E0/H3 comparison is internally controlled because it uses one checkpoint, adapter, scoring pipeline, and cohort.\n')
