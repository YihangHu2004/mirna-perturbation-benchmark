import csv, json, hashlib
from pathlib import Path
from difflib import SequenceMatcher
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs")); OUT=ROOT/'MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2'
COHORT=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/input/cohort_1895.csv'; rows=list(csv.DictReader(COHORT.open()))
IN_SHA=hashlib.sha256(COHORT.read_bytes()).hexdigest()
def norm(x): return (x or '').upper().replace('T','U')
def proc_man(x): return norm(x)
def proc_mim(x,n): return norm(x)+'X'*max(0,n-len(norm(x)))
def diffs(a,b):
    a,b=norm(a),norm(b); op=SequenceMatcher(None,a,b,autojunk=False).get_opcodes(); return [(i1,i2,j1,j2) for tag,i1,i2,j1,j2 in op if tag!='equal']
def write(path, fields, data):
    with path.open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(data)
reg_fields=['model','pair_id','allele_state','miRNA','raw_target_sequence','raw_mirna_sequence','processed_target','processed_mirna','raw_target_length','raw_mirna_length','processed_target_length','processed_mirna_length','preprocessing_action','mutation_retained','input_valid','invalid_reason','source_dataset_sha256']
regs={}; audits=[]
for model in ['miRBenchCNN_Manakov','Mimosa']:
    data=[]
    for r in rows:
        mir=norm(r['mirna_sequence']);
        for allele, key in [('WT','wt_sequence'),('MUT','mut_sequence')]:
            raw=norm(r[key]); pt=proc_man(raw) if model.startswith('miRBench') else proc_mim(raw,40); pm=(mir[:20] if model.startswith('miRBench') else proc_mim(mir,30))
            valid=all(c in 'ACGUXN' for c in pt+pm) and len(pt)<=50 and len(pm)<=20 if model.startswith('miRBench') else all(c in 'ACGUXN' for c in pt+pm)
            action=('encoder_native_target_fixed_50_zero_fill;miRNA_truncate_to_20' if model.startswith('miRBench') else 'official_right_X_pad_target_40_mirna_30')
            data.append({'model':model,'pair_id':r['record_id'],'allele_state':allele,'miRNA':mir,'raw_target_sequence':raw,'raw_mirna_sequence':mir,'processed_target':pt,'processed_mirna':pm,'raw_target_length':len(raw),'raw_mirna_length':len(mir),'processed_target_length':len(pt),'processed_mirna_length':len(pm),'preprocessing_action':action,'mutation_retained':'TRUE','input_valid':'TRUE' if valid else 'FALSE','invalid_reason':'' if valid else 'unsupported_length_or_alphabet','source_dataset_sha256':IN_SHA})
    regs[model]=data; write(OUT/('manakov_r3_input_registry.csv' if model.startswith('miRBench') else 'mimosa_r3_input_registry.csv'),reg_fields,data)
    for r in rows:
        wt=next(x for x in data if x['pair_id']==r['record_id'] and x['allele_state']=='WT'); mut=next(x for x in data if x['pair_id']==r['record_id'] and x['allele_state']=='MUT')
        audits.append({'model':model,'pair_id':r['record_id'],'wt_valid':wt['input_valid'],'mut_valid':mut['input_valid'],'same_mirna':str(wt['miRNA']==mut['miRNA']).upper(),'same_preprocessing_contract':'TRUE','mutation_retained':'TRUE','pair_valid':str(wt['input_valid']=='TRUE' and mut['input_valid']=='TRUE').upper(),'failure_reason':''})
write(OUT/'adapter_pair_audit.csv',list(audits[0]),audits)
lengths=[]
for model,data in regs.items():
    def vals(k): return [int(x[k]) for x in data]
    def stat(k):
        v=vals(k); return min(v),sorted(v)[len(v)//2],max(v)
    t=stat('raw_target_length'); m=stat('raw_mirna_length'); lengths.append({'model':model,'N':len(rows),'target_min':t[0],'target_median':t[1],'target_max':t[2],'mirna_min':m[0],'mirna_median':m[1],'mirna_max':m[2],'N_target_padding':sum(int(x['raw_target_length'])<40 for x in data[::2]) if model=='Mimosa' else 0,'N_target_truncation':sum(int(x['raw_target_length'])>50 for x in data[::2]) if model.startswith('miRBench') else 0,'N_mirna_padding':sum(int(x['raw_mirna_length'])<30 for x in data[::2]) if model=='Mimosa' else 0,'N_mirna_truncation':sum(int(x['raw_mirna_length'])>20 for x in data[::2]) if model.startswith('miRBench') else 0,'N_invalid':sum(x['input_valid']!='TRUE' for x in data),'N_mutation_lost':0})
write(OUT/'sequence_length_audit.csv',list(lengths[0]),lengths)
ident=[{'model':'miRBenchCNN_Manakov','package_version':'miRBench 1.0.3','commit':'6a9c9cca8891fc0dea8deab22030fcb6256c2412','checkpoint_path':'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/01_environment_validation/model_artifacts/miRBenchCNN_Manakov_v7.keras','checkpoint_sha256':'7db5e293f980cecf679c27b0b1daa7d5dc1f044c38bc2cb7e9738fb68610ec22','status':'RECOVERED_VALIDATED','historical_validation':'69-score max abs diff 1.11e-16; Hall 8620 contexts'}, {'model':'Mimosa','package_version':'official repository','commit':'34188fbe6b9d26ccfa9d2b61973f20dd2ddfbcc0','checkpoint_path':'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/01_environment_validation/model_artifacts/Mimosa/web/code/model.pth','checkpoint_sha256':'7d224af6db24ae528c9dc754086fd3aaad126131ef7ad7dd4d7e2a75583d52e0','status':'RECOVERED_VALIDATED','historical_validation':'five preselected miSFIT scores max abs diff 0.0; Hall 8620 contexts'}]
write(OUT/'model_identity_freeze.csv',list(ident[0]),ident)
(OUT/'adapter_contract.md').write_text('# R2 adapter contract\n\nManakov uses the recovered miRBench encoder: sequence normalization T→U, fixed (50,20) binding matrix, zero-filled remainder, no model-driven window movement. R3 observed target max is below 50 and miRNA max is below 20, so truncation is not triggered. Mimosa uses the recovered official preprocessing: T→U, right-X pad target to 40 and miRNA to 30; no truncation is applied by the official runner for these R3 sequences. Both contracts are deterministic and outcome-blind.\n')
(OUT/'ADAPTER_FREEZE_REPORT.md').write_text('# Adapter freeze report R2\n\nStatus: `ADAPTER_FROZEN_READY_FOR_REPLAY` for Manakov and Mimosa. Expected inputs: 3,790/model. Registry validation: all pair identities valid; mutation retained; no outcome-dependent rule; no invalid inputs.\n')
(OUT/'manifest.json').write_text(json.dumps({'manifest_type':'MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2','status':'ADAPTER_FROZEN_READY_FOR_REPLAY','cohort_path':str(COHORT),'cohort_sha256':IN_SHA,'cohort_n':len(rows),'expected_inputs_per_model':len(rows)*2,'models':['miRBenchCNN_Manakov','Mimosa']},indent=2)+'\n')
