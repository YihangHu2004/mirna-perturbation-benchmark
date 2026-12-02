import csv, pathlib, importlib.util
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=pathlib.Path(__file__).resolve().parent
R3=ROOT/'MIRNA_WT_MUT_FULL_REBUILD_REPRODUCTION_R3'
REG=ROOT/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv'
MIR='CAAAGTGCTTACAGTGCAGGTAG'
def rd(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wr(p,rows,fields):
    p.parent.mkdir(parents=True,exist_ok=True)
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
rows=rd(REG)
req=[{'request_id':r['variant_id'],'record_id':r['variant_id'],'pmid':'','model':'','role':'variant','mirna_sequence':MIR,'target_sequence':r['sequence_5to3']} for r in rows]
for model,fn in [('RNAduplex','rnaduplex_adapter.py'),('RNAhybrid','rnahybrid_adapter.py'),('miRanda','miranda_adapter.py')]:
    spec=importlib.util.spec_from_file_location(model,R3/'adapters'/fn);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);out=[]
    for q in req:
        x=mod.score(q);out.append({'variant_id':q['request_id'],'model':model,'raw_score':x.get('raw_score'),'oriented_score':x.get('oriented_score'),'status':x.get('status'),'error_type':x.get('failure_reason',''),'authority_id':model})
    wr(OUT/f'03_dnv_scores/raw/{model}.csv',out,list(out[0]));print(model,sum(x['status']=='SUCCESS' for x in out),len(out))
