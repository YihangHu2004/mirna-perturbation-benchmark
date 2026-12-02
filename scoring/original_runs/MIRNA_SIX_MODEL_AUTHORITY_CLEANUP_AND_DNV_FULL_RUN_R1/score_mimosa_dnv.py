import csv,pathlib,sys,torch
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=pathlib.Path(__file__).resolve().parent
REG=ROOT/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv'
MIR='CAAAGTGCTTACAGTGCAGGTAG'
sys.path.insert(0,'/private/tmp/Mimosa_nextgen/web/code')
from encoding import get_embedding,Smith_Waterman
from transfomer import Transformer
import __main__;__main__.Transformer=Transformer
m=torch.load('/private/tmp/Mimosa_nextgen/web/code/model.pth',map_location='cpu',weights_only=False);m.eval()
def rd(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wr(p,rows,fields):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def one(t):
    mb=t.replace('T','U')+'X'*(40-len(t));mi=MIR.replace('T','U')+'X'*(30-len(MIR));_,pm,pmi=Smith_Waterman(mi[:10],mb);pmi=pmi+[0]*(len(mi)-10)
    with torch.no_grad():return float(m(torch.tensor([get_embedding(mb)]),torch.tensor([get_embedding(mi)]),torch.tensor([pm]),torch.tensor([pmi]))[0,1])
rows=rd(REG);out=[]
for r in rows:
    v=one(r['sequence_5to3']);out.append({'variant_id':r['variant_id'],'model':'Mimosa','raw_score':v,'oriented_score':v,'status':'SUCCESS' if np.isfinite(v) else 'FAILED','error_type':'','authority_id':'Mimosa frozen official checkpoint'})
wr(OUT/'03_dnv_scores/raw/Mimosa.csv',out,list(out[0]));print('Mimosa',len(out))
