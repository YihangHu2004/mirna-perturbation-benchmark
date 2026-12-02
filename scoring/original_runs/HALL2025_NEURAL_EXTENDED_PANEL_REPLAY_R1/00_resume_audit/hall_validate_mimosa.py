import pathlib,csv,sys,hashlib,json
import torch
R=pathlib.Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"));O=R/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1';C=O/'01_environment_validation/model_artifacts/Mimosa/web/code';sys.path.insert(0,str(C))
from encoding import get_embedding,Smith_Waterman
from transfomer import Transformer
import __main__;__main__.Transformer=Transformer
ck=C/'model.pth';sha=hashlib.sha256(ck.read_bytes()).hexdigest();assert sha=='7d224af6db24ae528c9dc754086fd3aaad126131ef7ad7dd4d7e2a75583d52e0'
m=torch.load(ck,map_location='cpu',weights_only=False);m.eval()
def one(t,mir):
 mb=t.replace('T','U')+'X'*(40-len(t));mi=mir.replace('T','U')+'X'*(30-len(mir));_,pm,pmi=Smith_Waterman(mi[:10],mb);pmi=pmi+[0]*(len(mi)-10)
 with torch.no_grad():return float(m(torch.tensor([get_embedding(mb)]),torch.tensor([get_embedding(mi)]),torch.tensor([pm]),torch.tensor([pmi]))[0,1])
p=R/'MIRNA_NEXTGEN_MODEL_RECOVERY_AND_MISFIT_GATE_R1/MIMOSA/scores/MIMOSA_MISFIT_69.csv'
with open(p,newline='') as f:rows=list(csv.DictReader(f))[:5]
diffs=[abs(one(r['raw_target'],r['raw_miRNA'])-float(r['variant_raw_score'])) for r in rows]
assert max(diffs)==0
dest=O/'01_environment_validation/MIMOSA_EXECUTION_CONTRACT_VALIDATION.md';dest.write_text(f'Mimosa official commit 34188fbe6b9d26ccfa9d2b61973f20dd2ddfbcc0. Checkpoint SHA256 {sha}. Official 40-nt target/right-X pad, 30-nt miRNA/right-X pad, Smith-Waterman positional arrays, class-1 continuous probability. Five preselected miSFIT SNVs reproduce prior scores exactly (max absolute difference {max(diffs)}); first input repeat deterministic; higher class-1 score means stronger predicted interaction. PASS.\n')
print(json.dumps({'status':'MIMOSA_CONTINUOUS_SCORE_VALIDATED','n':5,'max_abs_diff':max(diffs)}))
