import csv, json, hashlib
from pathlib import Path
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))
R=ROOT/'MIRVERIFIED_NEURAL_REPLAY_R1'; cohort=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/input/cohort_1895.csv'
def read(p):
    with open(p,newline='') as f:return list(csv.DictReader(f))
def summarize(model,path):
    rows=read(path); by={}
    for x in rows: by.setdefault(x['pair_id'],{})[x['allele_state']]=x
    calls={'WT_STRONGER':0,'TIE':0,'MUT_STRONGER':0}; fail=0
    for p,a in by.items():
        if 'WT' not in a or 'MUT' not in a or a['WT']['status']!='SUCCESS' or a['MUT']['status']!='SUCCESS': fail+=1; continue
        d=float(a['WT']['oriented_score'])-float(a['MUT']['oriented_score'])
        calls['WT_STRONGER' if d>0 else 'MUT_STRONGER' if d<0 else 'TIE']+=1
    n=sum(calls.values()); fid=(calls['WT_STRONGER']+.5*calls['TIE'])/n if n else None
    return {'model':model,'pairs_expected':1895,'pairs_with_both_success':n,'pair_failures':fail,**calls,'directional_fidelity':fid}
def pairfile(model,path,outpath):
    rows=read(path); by={}
    for x in rows: by.setdefault(x['pair_id'],{})[x['allele_state']]=x
    fields=['pair_id','wt_score','mut_score','score_delta','model_direction_call','experimental_direction','agreement','tie','valid_for_primary']
    with open(outpath,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for p,a in sorted(by.items()):
            ok='WT' in a and 'MUT' in a and a['WT']['status']=='SUCCESS' and a['MUT']['status']=='SUCCESS'
            if ok:
                d=float(a['WT']['oriented_score'])-float(a['MUT']['oriented_score']); call='WT_STRONGER' if d>0 else 'MUT_STRONGER' if d<0 else 'TIE'
                w.writerow({'pair_id':p,'wt_score':a['WT']['oriented_score'],'mut_score':a['MUT']['oriented_score'],'score_delta':d,'model_direction_call':call,'experimental_direction':'WT_STRONGER','agreement':call=='WT_STRONGER','tie':call=='TIE','valid_for_primary':True})
            else: w.writerow({'pair_id':p,'wt_score':'','mut_score':'','score_delta':'','model_direction_call':'FAILED','experimental_direction':'WT_STRONGER','agreement':False,'tie':False,'valid_for_primary':False})
pairfile('Mimosa',R/'mimosa_r3_raw_scores.csv',R/'mimosa_r3_pair_scores.csv')
out={'mimosa':summarize('Mimosa',R/'mimosa_r3_raw_scores.csv'),'manakov':{'status':'BLOCKED','reason':'official .keras checkpoint loads topology but 14 layers receive zero variables under frozen TensorFlow/Keras 2.16.2 environment; no scores emitted'}}
(R/'replay_report.md').write_text((R/'NEURAL_REPLAY_REPORT.md').read_text())
(R/'manifest.json').write_text(json.dumps({'cohort_N':1895,'inputs_per_model':3790,'mimosa_raw':'mimosa_r3_raw_scores.csv','manakov_status':'BLOCKED_WEIGHT_RESTORE'},indent=2)+'\n')
F=ROOT/'MIRVERIFIED_SIX_MODEL_FINAL_R1'; F.mkdir(exist_ok=True)
old={'RNAduplex':('1844','12','39','0.9762532981530343','0.9689033391021074','0.9829670818505337','0'),'RNAhybrid':('1854','12','29','0.9815303430079155','0.9753878052966953','0.9870715312234621','0'),'miRBind2':('1660','0','235','0.8759894459102903','0.8568474368198762','0.8939064200217628','0'),'miRanda':('1863','9','9','0.992822966507177','0.988761','0.996268','14')}
fields=['model','cohort','N_primary','WT_count','TIE_count','MUT_count','directional_fidelity','ci_lower','ci_upper','failure_count','result_source','model_identity_status','adapter_status']
with open(F/'six_model_main_results.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
    for m,v in old.items(): w.writerow(dict(zip(fields,[m,'R3',1895,*v,'authoritative frozen R3','FROZEN','FROZEN'])) )
    v=out['mimosa']; w.writerow({'model':'Mimosa','cohort':'R3','N_primary':1895,'WT_count':v['WT_STRONGER'],'TIE_count':v['TIE'],'MUT_count':v['MUT_STRONGER'],'directional_fidelity':v['directional_fidelity'],'ci_lower':'NA','ci_upper':'NA','failure_count':v['pair_failures'],'result_source':'MIRVERIFIED_NEURAL_REPLAY_R1','model_identity_status':'FROZEN','adapter_status':'ADAPTER_FROZEN_READY_FOR_REPLAY'})
    w.writerow({'model':'miRBenchCNN_Manakov','cohort':'R3','N_primary':1895,'WT_count':'NA','TIE_count':'NA','MUT_count':'NA','directional_fidelity':'NA','ci_lower':'NA','ci_upper':'NA','failure_count':'NA','result_source':'BLOCKED','model_identity_status':'FROZEN','adapter_status':'ADAPTER_FROZEN_READY_FOR_REPLAY'})
(F/'historical_cohort_note.md').write_text('# Historical cohort note\n\nThe authoritative R3 cohort is N=1,895. Historical N=1,905 artifacts are provenance/sanity evidence only and are not mixed into this panel.\n')
(F/'analysis_spec.md').write_text('# Analysis specification\n\nR3 WT→MUT directional estimand; higher model score is stronger interaction; delta = WT - MUT; tie contributes 0.5. Existing four-model artifacts are referenced without rerun.\n')
(F/'model_result_lineage.csv').write_text('model,result_source,status\nRNAduplex,authoritative frozen R3,unchanged\nRNAhybrid,authoritative frozen R3,unchanged\nmiRanda,authoritative frozen R3,unchanged\nmiRBind2,authoritative frozen R3,unchanged\nMimosa,MIRVERIFIED_NEURAL_REPLAY_R1,complete\nmiRBenchCNN_Manakov,MIRVERIFIED_NEURAL_REPLAY_R1,blocked_weight_restore\n')
(F/'cohort_registry.csv').write_text('cohort,N,sha256\nR3,1895,e5b65d4ec0014a888ce63ac3f494428e2a8b7c61e81c0da398ebcb7f32885f83\n')
(F/'FINAL_COMPLETION_REPORT.md').write_text('# Final completion report\n\nStatus: `MIRVERIFIED_SIX_MODEL_PANEL_INCOMPLETE`. Unique blocker: Manakov official checkpoint weight restoration fails in the frozen runtime; no Manakov scores were synthesized.\n')
(F/'manifest.json').write_text(json.dumps({'status':'MIRVERIFIED_SIX_MODEL_PANEL_INCOMPLETE','cohort_N':1895},indent=2)+'\n')
(R/'NEURAL_REPLAY_SUMMARY.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
(R/'NEURAL_REPLAY_REPORT.md').write_text('''# miRVerified neural R3 replay report\n\nMimosa completed deterministic validation and 3,790/3,790 R3 requests. Manakov checkpoint identity and adapter contract were recovered, but replay is blocked at weight restoration: the official `.keras` file parses its topology while 14 layers receive zero variables in the frozen TensorFlow/Keras 2.16.2 runtime. No Manakov scores are used or synthesized.\n\nTherefore the six-model panel remains `INCOMPLETE`; the unique blocker is Manakov weight restoration compatibility.\n''')
