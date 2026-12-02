import csv,pathlib,subprocess,tempfile,os
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=pathlib.Path(__file__).resolve().parent
REG=ROOT/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv'
MIR='CAAAGTGCTTACAGTGCAGGTAG'
def rd(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t' if str(p).endswith('.tsv') else ','))
def wr(p,rows,fields):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
rows=rd(REG)
ck=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/models/miRBind2/models/pairwise_onehot_model_20260105_200141.pt'
pred=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/models/miRBind2/code/pairwise_binding_site_model/inference/predict.py'
py=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3/environments/mirbind2/bin/python'
with tempfile.TemporaryDirectory() as td:
    inp=pathlib.Path(td)/'in.tsv';outp=pathlib.Path(td)/'out.tsv'
    with open(inp,'w') as f:
        f.write('target\tmiRNA\tlabel\n')
        for r in rows:f.write(f"{r['sequence_5to3']}\t{MIR}\t0\n")
    env=dict(os.environ);env['OMP_NUM_THREADS']='1';env['MKL_NUM_THREADS']='1';env.pop('PYTHONPATH',None)
    z=subprocess.run([str(py),str(pred),'--model_path',str(ck),'--input_file',str(inp),'--output_file',str(outp),'--model_type','pairwise_onehot','--batch_size','64'],capture_output=True,text=True,env=env,timeout=600)
    if z.returncode:raise SystemExit(z.stderr)
    pr=rd(outp);out=[{'variant_id':r['variant_id'],'model':'miRBind2','raw_score':float(p['prediction_score']),'oriented_score':float(p['prediction_score']),'status':'SUCCESS','error_type':'','authority_id':'miRBind2 frozen pairwise checkpoint'} for r,p in zip(rows,pr)]
wr(OUT/'03_dnv_scores/raw/miRBind2.csv',out,list(out[0]));print('miRBind2',len(out))
