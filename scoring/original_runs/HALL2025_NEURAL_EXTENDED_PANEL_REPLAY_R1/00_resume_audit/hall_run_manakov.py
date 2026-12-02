import sys,types,csv,pathlib,hashlib,json,shutil
import numpy as np,pandas as pd
R=pathlib.Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"));O=R/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1';A=O/'01_environment_validation/model_artifacts';CK=A/'miRBenchCNN_Manakov_v7.keras'
assert hashlib.sha256(CK.read_bytes()).hexdigest()=='7db5e293f980cecf679c27b0b1daa7d5dc1f044c38bc2cb7e9738fb68610ec22'
sys.path.insert(0,str(A/'miRBench/src'))
torch=types.ModuleType('torch');utils=types.ModuleType('torch.utils');data=types.ModuleType('torch.utils.data');data.Dataset=object;data.TensorDataset=object;data.DataLoader=object;utils.data=data;torch.utils=utils;nn=types.ModuleType('torch.nn');nn.Module=object;torch.nn=nn
sys.modules.update({'torch':torch,'torch.utils':utils,'torch.utils.data':data,'torch.nn':nn,'torch.nn.functional':types.ModuleType('torch.nn.functional')})
sys.modules['RNA']=types.ModuleType('RNA')
import miRBench.predictor as mp
from miRBench.encoder import get_encoder
from miRBench.predictor import get_predictor
from tensorflow import keras
cache=A/'manakov_cache';dest=cache/'miRBenchCNN_Manakov';dest.mkdir(parents=True,exist_ok=True);shutil.copy2(CK,dest/CK.name);mp.CACHE_PATH=cache
def loader(*args,**kwargs):return keras.models.load_model(CK,compile=False)
mp.get_model=loader;enc=get_encoder('miRBenchCNN_Manakov');pred=get_predictor('miRBenchCNN_Manakov')
old=pd.read_csv(R/'MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/inputs.csv');ref=pd.read_csv(R/'MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/scores_frozen.csv');assert len(old)==len(ref)==69
v=np.asarray(pred.predict(enc(old),verbose=0)).reshape(-1);diff=float(np.max(np.abs(v-ref.raw_score.to_numpy(float))));assert diff<=1e-7,diff
(O/'01_environment_validation/MANAKOV_EXECUTION_VALIDATION.md').write_text(f'Official miRBench commit 6a9c9cca8891fc0dea8deab22030fcb6256c2412; checkpoint SHA256 {hashlib.sha256(CK.read_bytes()).hexdigest()}. Fresh 69-SNV score replay maximum absolute difference {diff}; PASS <= 1e-7.\n')
rows=pd.read_csv(O/'02_model_inputs/MANAKOV_HALL_INPUT_REGISTRY.csv');assert len(rows)==8620 and rows.target_sequence.str.len().eq(50).all()
M={'miR-124':'UAAGGCACGCGGUGAAUGCCAA','miR-155':'UUAAUGCUAAUCGUGAUAGGGGU'};rows['noncodingRNA']=rows.miRNA.map(M);rows['gene']=rows.target_sequence
scores=[]
for j in range(0,len(rows),256):
 q=rows.iloc[j:j+256].reset_index(drop=True);s=np.asarray(pred.predict(enc(q),verbose=0)).reshape(-1);scores.extend(s.tolist())
assert len(scores)==8620 and np.isfinite(scores).all()
out=O/'03_raw_predictions';out.mkdir(exist_ok=True)
with open(out/'miRBenchCNN_Manakov_context_predictions.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['model','miRNA','site_id','context_id','raw_score','oriented_score','status','failure_reason','input_sha256']);w.writeheader()
 for (_,r),v in zip(rows.iterrows(),scores):w.writerow({'model':'miRBenchCNN_Manakov','miRNA':r.miRNA,'site_id':r.site_id,'context_id':r.context_id,'raw_score':v,'oriented_score':v,'status':'SUCCESS','failure_reason':'','input_sha256':r.input_sha256})
print(json.dumps({'model':'miRBenchCNN_Manakov','n':len(scores),'old69_max_abs_diff':diff,'status':'PASS'}))
