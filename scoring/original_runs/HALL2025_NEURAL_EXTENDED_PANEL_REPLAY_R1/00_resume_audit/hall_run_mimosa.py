import csv,sys,pathlib,json,hashlib
import torch
R=pathlib.Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))
O=R/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1'
C=O/'01_environment_validation/model_artifacts/Mimosa/web/code'
sys.path.insert(0,str(C))
from encoding import get_embedding,Smith_Waterman
from transfomer import Transformer
import __main__;__main__.Transformer=Transformer
ck=C/'model.pth'
assert hashlib.sha256(ck.read_bytes()).hexdigest()=='7d224af6db24ae528c9dc754086fd3aaad126131ef7ad7dd4d7e2a75583d52e0'
m=torch.load(ck,map_location='cpu',weights_only=False);m.eval()
M={'miR-124':'UAAGGCACGCGGUGAAUGCCAA','miR-155':'UUAAUGCUAAUCGUGAUAGGGGU'}
with open(O/'02_model_inputs/Mimosa_HALL_INPUT_REGISTRY.csv',newline='') as f:rows=list(csv.DictReader(f))
assert len(rows)==8620
def one(t,mi):
 mb=t.replace('T','U')+'X'*(40-len(t));mi=mi.replace('T','U')+'X'*(30-len(mi));_,pm,pmi=Smith_Waterman(mi[:10],mb);pmi=pmi+[0]*(len(mi)-10)
 with torch.no_grad():return float(m(torch.tensor([get_embedding(mb)]),torch.tensor([get_embedding(mi)]),torch.tensor([pm]),torch.tensor([pmi]))[0,1])
assert all(len(r['target_sequence'])==40 for r in rows)
v=one(rows[0]['target_sequence'],M[rows[0]['miRNA']]);assert v==one(rows[0]['target_sequence'],M[rows[0]['miRNA']])
out=O/'03_raw_predictions';out.mkdir(exist_ok=True)
with open(out/'Mimosa_context_predictions.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['model','miRNA','site_id','context_id','raw_score','oriented_score','status','failure_reason','input_sha256']);w.writeheader()
 for i,r in enumerate(rows):
  score=one(r['target_sequence'],M[r['miRNA']]);w.writerow({'model':'Mimosa','miRNA':r['miRNA'],'site_id':r['site_id'],'context_id':r['context_id'],'raw_score':score,'oriented_score':score,'status':'SUCCESS','failure_reason':'','input_sha256':r['input_sha256']})
print(json.dumps({'model':'Mimosa','n':len(rows),'status':'PASS'}))
