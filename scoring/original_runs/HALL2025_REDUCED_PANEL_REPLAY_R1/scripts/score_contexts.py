from pathlib import Path
import sys, subprocess, tempfile, re
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parents[1]
REG=pd.read_csv(ROOT/'HALL2025_BENCHMARK_REDEFINITION_GATE1_5_R1/01_benchmark_registry/HALL_CONTEXT_REPORTER_REGISTRY.csv')
MOD=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3'
RNAPY=str(MOD/'environments/rnaduplex/lib/python3.12/site-packages')
RH=str(MOD/'environments/rnahybrid/bin/RNAhybrid')
MI=str(MOD/'environments/miranda/bin/miranda')
MIRSEQ={'miR-124':'UAAGGCACGCGGUGAAUGCCAA','miR-155':'UUAAUGCUAAUCGUGAUAGGGGU'}

def one(x):
    model,mir,target,rid=x
    try:
        if model=='RNAduplex':
            if RNAPY not in sys.path: sys.path.insert(0,RNAPY)
            import RNA
            raw=float(RNA.duplexfold(mir,target).energy)
            return raw,-raw,'SUCCESS','','ViennaRNA Python bindings 2.7.0'
        if model=='RNAhybrid':
            p=subprocess.run([RH,'-m','10000','-b','1','-c','-s','3utr_human','-p','1.0',target,mir],text=True,capture_output=True,timeout=30)
            if p.returncode: raise RuntimeError(p.stderr.strip() or f'exit {p.returncode}')
            raw=float([z for z in p.stdout.splitlines() if z.strip()][0].split(':')[4])
            return raw,-raw,'SUCCESS','','RNAhybrid 2.1.2; frozen arguments'
        with tempfile.TemporaryDirectory(prefix='hall_miranda_') as td:
            q=Path(td)/'q.fa'; t=Path(td)/'t.fa'
            q.write_text(f'>{rid}__miRNA\n{mir}\n'); t.write_text(f'>{rid}__target\n{target}\n')
            p=subprocess.run([MI,str(q),str(t),'-sc','0','-en','0','-quiet'],text=True,capture_output=True,timeout=30)
        if p.returncode: raise RuntimeError(p.stderr.strip() or f'exit {p.returncode}')
        vals=[float(z) for z in re.findall(r'(?im)^\s*Forward:\s*Score:\s*([-+]?\d+(?:\.\d+)?)',p.stdout)]
        if not vals: raise RuntimeError('no miRanda alignment score reported')
        raw=max(vals); return raw,raw,'SUCCESS','','miRanda 3.3a; frozen arguments'
    except Exception as e:
        return np.nan,np.nan,'FAILED',f'{type(e).__name__}: {e}','frozen adapter execution'

outdir=OUT/'01_raw_predictions';outdir.mkdir(parents=True,exist_ok=True)
for model in ['RNAduplex','RNAhybrid','miRanda']:
    out=outdir/f'{model}_context_predictions.csv'
    if out.exists(): continue
    args=[(model,MIRSEQ[r.miRNA],r.reporter_sequence,f'{r.miRNA}|{r.site_id}|{r.context_id}') for r in REG.itertuples(index=False)]
    with ThreadPoolExecutor(max_workers=8) as ex: values=list(ex.map(one,args))
    d=REG[['site_id','miRNA','context_id']].copy();d.insert(0,'model',model)
    d[['raw_score','oriented_score','status','failure_reason','runtime_metadata']]=pd.DataFrame(values,index=d.index)
    d.to_csv(out,index=False)
    print(model,int(d.status.eq('SUCCESS').sum()),len(d))
