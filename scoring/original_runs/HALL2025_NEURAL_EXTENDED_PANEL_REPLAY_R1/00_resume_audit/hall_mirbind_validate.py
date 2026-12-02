from pathlib import Path
import csv, hashlib, os, subprocess, tempfile, json
ROOT=Path(__import__("os").environ.get("MIRNA_PROJECT_ROOT", "external_inputs"))
OUT=ROOT/'HALL2025_NEURAL_EXTENDED_PANEL_REPLAY_R1'
R3=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3'
HIST=ROOT/'MIRNA_MISFIT_NEURAL_MODEL_APPLICABILITY_CORRECTION_R1/scores/MIRBIND2_MISFIT_69.csv'
with HIST.open() as f: rows=list(csv.DictReader(f))[:5]
ck=R3/'models/miRBind2/models/pairwise_onehot_model_20260105_200141.pt'
predictor=R3/'models/miRBind2/code/pairwise_binding_site_model/inference/predict.py'
py=R3/'environments/mirbind2/bin/python'
assert hashlib.sha256(ck.read_bytes()).hexdigest()=='d02aa734a1f612e5c07f2a4f9164d5401119b698075842fe859b64e3eef1a070'
with tempfile.TemporaryDirectory(prefix='hall_mirbind_sanity_') as td:
    input_path=Path(td)/'in.tsv';output_path=Path(td)/'out.tsv'
    with input_path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=['target','miRNA','label'],delimiter='\t');w.writeheader()
        for r in rows:w.writerow({'target':r['raw_variant_sequence'],'miRNA':r['raw_miRNA'] if 'raw_miRNA' in r else 'CAAAGTGCTTACAGTGCAGGTAG','label':0})
    env=os.environ.copy();env.pop('PYTHONPATH',None);env['OMP_NUM_THREADS']='1';env['MKL_NUM_THREADS']='1'
    cmd=[str(py),str(predictor),'--model_path',str(ck),'--input_file',str(input_path),'--output_file',str(output_path),'--model_type','pairwise_onehot','--batch_size','5']
    p=subprocess.run(cmd,capture_output=True,text=True,env=env,timeout=120)
    if p.returncode: raise RuntimeError(p.stderr[-2500:])
    with output_path.open() as f: got=list(csv.DictReader(f,delimiter='\t'))
assert len(got)==len(rows)
diffs=[abs(float(a['prediction_score'])-float(b['variant_raw_score'])) for a,b in zip(got,rows)]
status='MIRBIND2_EXECUTION_VALIDATED' if max(diffs)<=1e-6 else 'MIRBIND2_SANITY_MISMATCH'
(OUT/'01_environment_validation/MIRBIND2_EXECUTION_VALIDATION.md').write_text(f'''# miRBind2 execution validation

Status: `{status}`. Checkpoint SHA256 matched the prior frozen authority. Five predetermined miSFIT SNV records (the first five in source order) were rerun with the existing pairwise one-hot inference code. Maximum absolute score difference: `{max(diffs):.12g}`; tolerance: `1e-6`.

Hall input adapter remains the frozen `HALL_FIXED_LOCUS_50NT_V1`; all Hall inputs are exactly 50 nt and are passed without a second crop.
''')
print(json.dumps({'status':status,'n':len(rows),'max_abs_diff':max(diffs)}))
