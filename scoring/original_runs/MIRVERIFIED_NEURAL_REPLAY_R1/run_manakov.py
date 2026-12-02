import sys, types, csv, hashlib, shutil
from pathlib import Path
import numpy as np, pandas as pd
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs")); H=ROOT/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1'; R2=ROOT/'MIRVERIFIED_NEURAL_ADAPTER_FREEZE_R2'; OUT=ROOT/'MIRVERIFIED_NEURAL_REPLAY_R1'
A=H/'01_environment_validation/model_artifacts'; CK=A/'miRBenchCNN_Manakov_v7.keras'
sys.path.insert(0,str(A/'miRBench/src'))
bio=types.ModuleType('Bio'); pairwise2=types.ModuleType('Bio.pairwise2'); bio.pairwise2=pairwise2; sys.modules.update({'Bio':bio,'Bio.pairwise2':pairwise2})
torch=types.ModuleType('torch'); utils=types.ModuleType('torch.utils'); data=types.ModuleType('torch.utils.data'); data.Dataset=object; data.TensorDataset=object; data.DataLoader=object; utils.data=data; torch.utils=utils; nn=types.ModuleType('torch.nn'); nn.Module=object; torch.nn=nn; sys.modules.update({'torch':torch,'torch.utils':utils,'torch.utils.data':data,'torch.nn':nn,'torch.nn.functional':types.ModuleType('torch.nn.functional')}); sys.modules['RNA']=types.ModuleType('RNA')
from tensorflow import keras
# The official .keras artifact was serialized with the pre-Keras-3 module
# path ``keras.src.engine.functional``.  Current bundled Keras exposes the
# same Functional class under ``keras.src.models.functional``; provide a
# read-only import alias without modifying the checkpoint.
import importlib
_engine = types.ModuleType('keras.src.engine')
_functional = importlib.import_module('keras.src.models.functional')
_engine.functional = _functional
sys.modules.setdefault('keras.src.engine', _engine)
sys.modules.setdefault('keras.src.engine.functional', _functional)
class _CompatBatchNormalization(keras.layers.BatchNormalization):
    def __init__(self, *args, **kwargs):
        axis = kwargs.get('axis')
        if isinstance(axis, list) and len(axis) == 1:
            kwargs['axis'] = axis[0]
        super().__init__(*args, **kwargs)
# Keras deserializes the layer by its serialized module path, so patch the
# current class constructor for the legacy axis=[3] config as well.
_bn_init = keras.layers.BatchNormalization.__init__
def _legacy_bn_init(self, *args, **kwargs):
    axis = kwargs.get('axis')
    if isinstance(axis, list) and len(axis) == 1:
        kwargs['axis'] = axis[0]
    return _bn_init(self, *args, **kwargs)
keras.layers.BatchNormalization.__init__ = _legacy_bn_init
import miRBench.predictor as mp
from miRBench.encoder import get_encoder
from miRBench.predictor import get_predictor
assert hashlib.sha256(CK.read_bytes()).hexdigest()=='7db5e293f980cecf679c27b0b1daa7d5dc1f044c38bc2cb7e9738fb68610ec22'
def loader(*args,**kwargs): return keras.models.load_model(CK,compile=False,custom_objects={'BatchNormalization': _CompatBatchNormalization})
mp.get_model=loader; enc=get_encoder('miRBenchCNN_Manakov'); pred=get_predictor('miRBenchCNN_Manakov')
old=pd.read_csv(ROOT/'MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/inputs.csv'); ref=pd.read_csv(ROOT/'MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69/scores_frozen.csv'); v=np.asarray(pred.predict(enc(old),verbose=0)).reshape(-1); diff=float(np.max(np.abs(v-ref.raw_score.to_numpy(float))))
valid='PASS' if diff<=1e-7 else 'FAIL'
with open(OUT/'execution_validation.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['model','validation_source','n','max_abs_diff','tolerance','status']); w.writeheader(); w.writerow({'model':'miRBenchCNN_Manakov','validation_source':'MANAKOV_FRESH_OFFICIAL_PATH_VALIDATION_R1/04_misfit69','n':69,'max_abs_diff':diff,'tolerance':1e-7,'status':valid})
assert valid=='PASS'
rows=list(csv.DictReader((R2/'manakov_r3_input_registry.csv').open())); assert len(rows)==3790
out=[]
for j in range(0,len(rows),256):
 q=rows[j:j+256]; df=pd.DataFrame({'noncodingRNA':[x['processed_mirna'] for x in q],'gene':[x['processed_target'] for x in q]}); scores=np.asarray(pred.predict(enc(df),verbose=0)).reshape(-1)
 for x,s in zip(q,scores): out.append({'request_id':x['pair_id']+'__'+x['allele_state'],'pair_id':x['pair_id'],'allele_state':x['allele_state'],'raw_score':float(s),'oriented_score':float(s),'status':'SUCCESS' if np.isfinite(s) else 'FAILED','failure_reason':'' if np.isfinite(s) else 'non-finite','model':'miRBenchCNN_Manakov','model_version':'miRBench 1.0.3','checkpoint_sha256':hashlib.sha256(CK.read_bytes()).hexdigest()})
fields=list(out[0]);
with (OUT/'manakov_r3_raw_scores.csv').open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(out)
assert len(out)==3790 and len({(x['pair_id'],x['allele_state']) for x in out})==3790
