import sys,csv,hashlib
from pathlib import Path
import torch
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs")); H=ROOT/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1'; R2=ROOT/'MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2'; OUT=ROOT/'MIRVERIFIED_NEURAL_REPLAY_R1'; C=H/'01_environment_validation/model_artifacts/Mimosa/web/code'; sys.path.insert(0,str(C))
from encoding import get_embedding,Smith_Waterman
from transfomer import Transformer
import __main__; __main__.Transformer=Transformer
CK=C/'model.pth'; assert hashlib.sha256(CK.read_bytes()).hexdigest()=='7d224af6db24ae528c9dc754086fd3aaad126131ef7ad7dd4d7e2a75583d52e0'; m=torch.load(CK,map_location='cpu',weights_only=False); m.eval()
def one(target,mir):
 with torch.no_grad():
  score,pm,pmi=Smith_Waterman(mir[:10],target); pmi=pmi+[0]*(len(mir)-10)
  return float(m(torch.tensor([get_embedding(target)]),torch.tensor([get_embedding(mir)]),torch.tensor([pm]),torch.tensor([pmi]))[0,1])
old=list(csv.DictReader((ROOT/'MIRNA_NEXTGEN_MODEL_RECOVERY_AND_MISFIT_GATE_R1/MIMOSA/scores/MIMOSA_MISFIT_69.csv').open())); dif=[]
for r in old:
 dif.append(abs(one(r['raw_target'].replace('T','U')+'X'*max(0,40-len(r['raw_target'])),r['raw_miRNA'].replace('T','U')+'X'*max(0,30-len(r['raw_miRNA'])))-float(r['variant_raw_score'])))
vd=max(dif); status='PASS' if vd<=1e-7 else 'FAIL';
with open(OUT/'execution_validation_mimosa.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['model','validation_source','n','max_abs_diff','tolerance','status']); w.writeheader(); w.writerow({'model':'Mimosa','validation_source':'MIRNA_NEXTGEN_MODEL_RECOVERY_AND_MISFIT_GATE_R1/MIMOSA/scores/MIMOSA_MISFIT_69.csv','n':len(old),'max_abs_diff':vd,'tolerance':1e-7,'status':status})
assert status=='PASS'
rows=list(csv.DictReader((R2/'mimosa_r3_input_registry.csv').open())); assert len(rows)==3790; out=[]
for x in rows:
 try: s=one(x['processed_target'],x['processed_mirna']); st='SUCCESS'; err=''
 except Exception as e: s=''; st='FAILED'; err=type(e).__name__+': '+str(e)
 out.append({'request_id':x['pair_id']+'__'+x['allele_state'],'pair_id':x['pair_id'],'allele_state':x['allele_state'],'raw_score':s,'oriented_score':s,'status':st,'failure_reason':err,'model':'Mimosa','model_version':'official commit 34188fbe6b9d26ccfa9d2b61973f20dd2ddfbcc0','checkpoint_sha256':hashlib.sha256(CK.read_bytes()).hexdigest()})
with (OUT/'mimosa_r3_raw_scores.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
assert len(out)==3790 and len({(x['pair_id'],x['allele_state']) for x in out})==3790
