import csv,pathlib,hashlib,math
ROOT=pathlib.Path(__file__).resolve().parent
models=['RNAduplex','RNAhybrid','miRanda','miRBenchCNN_Manakov','miRBind2','Mimosa']
def rd(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wr(p,rows,fields):
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
rows_by={m:rd(ROOT/f'03_dnv_scores/raw/{m}.csv') for m in models}
if any(len(rows_by[m])!=2277 or any(x['status']!='SUCCESS' or not math.isfinite(float(x['oriented_score'])) for x in rows_by[m]) for m in models):raise SystemExit('DNV_SCORE_COMPLETENESS_FAIL')
reg={x['variant_id']:x for x in rd(ROOT.parent/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv')};long=[]
for m in models:
    for x in rows_by[m]:
        r=reg[x['variant_id']];long.append({'variant_id':x['variant_id'],'position_1':r['position_1'],'position_2':r['position_2'],'alt_base_1':r['alt_base_1'],'alt_base_2':r['alt_base_2'],'model':m,'raw_score':x['raw_score'],'oriented_score':x['oriented_score'],'status':x['status'],'authority_id':x['authority_id']})
wr(ROOT/'03_dnv_scores/frozen/DNV_SCORE_LONG_FROZEN.csv',long,list(long[0]))
mat=[]
for vid in reg:
    row={'variant_id':vid}
    for m in models:row[m]=next(x['oriented_score'] for x in rows_by[m] if x['variant_id']==vid)
    mat.append(row)
wr(ROOT/'03_dnv_scores/frozen/DNV_SCORE_MATRIX_FROZEN.csv',mat,list(mat[0]))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
wr(ROOT/'03_dnv_scores/frozen/SCORE_MANIFEST.csv',[{'file':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size} for p in [ROOT/'03_dnv_scores/frozen/DNV_SCORE_LONG_FROZEN.csv',ROOT/'03_dnv_scores/frozen/DNV_SCORE_MATRIX_FROZEN.csv']],['file','sha256','bytes'])
print('DNV_SCORE_FREEZE_COMPLETE',len(long),len(mat))
