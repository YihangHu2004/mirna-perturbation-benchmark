import csv, os, subprocess, tempfile, pathlib, json, hashlib
R=pathlib.Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))
O=R/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1'
M={'miR-124':'UAAGGCACGCGGUGAAUGCCAA','miR-155':'UUAAUGCUAAUCGUGAUAGGGGU'}
def read(p):
 with open(p,newline='') as f:return list(csv.DictReader(f))
rows=read(O/'02_model_inputs/miRBind2_HALL_INPUT_REGISTRY.csv')
assert len(rows)==8620 and all(x['miRNA'] in M and len(x['target_sequence'])==50 for x in rows)
ck=R/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/models/miRBind2/models/pairwise_onehot_model_20260105_200141.pt'
pred=R/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/models/miRBind2/code/pairwise_binding_site_model/inference/predict.py'
py=R/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/environments/mirbind2/bin/python'
assert hashlib.sha256(ck.read_bytes()).hexdigest()=='d02aa734a1f612e5c07f2a4f9164d5401119b698075842fe859b64e3eef1a070'
with tempfile.TemporaryDirectory() as td:
 inp=pathlib.Path(td)/'input.tsv'; out=pathlib.Path(td)/'output.tsv'
 with open(inp,'w') as f:
  f.write('target\tmiRNA\tlabel\n')
  for x in rows:f.write(f"{x['target_sequence']}\t{M[x['miRNA']]}\t0\n")
 env=dict(os.environ);env['OMP_NUM_THREADS']='1';env['MKL_NUM_THREADS']='1';env.pop('PYTHONPATH',None)
 q=subprocess.run([str(py),str(pred),'--model_path',str(ck),'--input_file',str(inp),'--output_file',str(out),'--model_type','pairwise_onehot','--batch_size','64'],capture_output=True,text=True,env=env,timeout=3600)
 if q.returncode:raise RuntimeError(q.stderr[-4000:])
 with open(out,newline='') as f:preds=list(csv.DictReader(f,delimiter='\t'))
assert len(preds)==len(rows)
dest=O/'03_raw_predictions';dest.mkdir(exist_ok=True)
with open(dest/'miRBind2_context_predictions.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['model','miRNA','site_id','context_id','raw_score','oriented_score','status','failure_reason','input_sha256']);w.writeheader()
 for x,y in zip(rows,preds):
  score=float(y['prediction_score']);w.writerow({'model':'miRBind2','miRNA':x['miRNA'],'site_id':x['site_id'],'context_id':x['context_id'],'raw_score':score,'oriented_score':score,'status':'SUCCESS','failure_reason':'','input_sha256':x['input_sha256']})
print(json.dumps({'model':'miRBind2','n':len(rows),'status':'PASS'}))
