import sys, types, hashlib, csv
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs")); A=ROOT/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1/01_environment_validation/model_artifacts'; R2=ROOT/'MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2'; OUT=ROOT/'MANAKOV_R3_REPLAY_R1'; CK=A/'miRBenchCNN_Manakov_v7.keras'
sys.path.insert(0,str(A/'miRBench/src'))
bio=types.ModuleType('Bio'); bio.pairwise2=types.ModuleType('Bio.pairwise2'); sys.modules.update({'Bio':bio,'Bio.pairwise2':bio.pairwise2})
torch=types.ModuleType('torch'); utils=types.ModuleType('torch.utils'); data=types.ModuleType('torch.utils.data'); data.Dataset=object; data.TensorDataset=object; data.DataLoader=object; utils.data=data; torch.utils=utils; nn=types.ModuleType('torch.nn'); nn.Module=object; torch.nn=nn; sys.modules.update({'torch':torch,'torch.utils':utils,'torch.utils.data':data,'torch.nn':nn,'torch.nn.functional':types.ModuleType('torch.nn.functional')}); sys.modules['RNA']=types.ModuleType('RNA')
from tensorflow import keras
import miRBench.predictor as mp
from miRBench.encoder import get_encoder
from miRBench.predictor import get_predictor
assert hashlib.sha256(CK.read_bytes()).hexdigest()=='7db5e293f980cecf679c27b0b1daa7d5dc1f044c38bc2cb7e9738fb68610ec22'
def loader(*args,**kwargs): return keras.models.load_model(CK,compile=False)
mp.get_model=loader; enc=get_encoder('miRBenchCNN_Manakov'); pred=get_predictor('miRBenchCNN_Manakov')
rows=list(csv.DictReader((R2/'manakov_r3_input_registry.csv').open())); out=[]
for j in range(0,len(rows),256):
 q=rows[j:j+256]; df=pd.DataFrame({'noncodingRNA':[x['processed_mirna'] for x in q],'gene':[x['processed_target'] for x in q]}); scores=np.asarray(pred.predict(enc(df),verbose=0)).reshape(-1)
 for x,s in zip(q,scores): out.append({'request_id':x['pair_id']+'__'+x['allele_state'],'pair_id':x['pair_id'],'allele_state':x['allele_state'],'raw_score':float(s),'oriented_score':float(s),'status':'SUCCESS' if np.isfinite(s) else 'FAILED','failure_reason':'' if np.isfinite(s) else 'non-finite','model':'miRBenchCNN_Manakov','model_version':'miRBench 1.0.3','checkpoint_sha256':hashlib.sha256(CK.read_bytes()).hexdigest()})
fields=list(out[0]);
with (OUT/'manakov_r3_raw_scores.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(out)
assert len(out)==3790 and len({(x['pair_id'],x['allele_state']) for x in out})==3790
print('returned',len(out),'success',sum(x['status']=='SUCCESS' for x in out))
