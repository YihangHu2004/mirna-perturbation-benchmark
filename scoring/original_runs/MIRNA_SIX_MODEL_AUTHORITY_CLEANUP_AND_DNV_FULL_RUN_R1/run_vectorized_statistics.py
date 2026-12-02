import csv, hashlib, json, itertools
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

ROOT=Path(__file__).resolve().parent.parent; OUT=Path(__file__).resolve().parent
REG=ROOT/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv'
MAT=OUT/'03_dnv_scores/frozen/DNV_SCORE_MATRIX_FROZEN.csv'
MODELS=['RNAduplex','RNAhybrid','miRanda','miRBenchCNN_Manakov','miRBind2','Mimosa']
PAIRS=[(i,j) for i in range(9) for j in range(i+1,9)]
def read(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def holm(p):
    p=np.asarray(p,float); o=np.argsort(p); a=np.empty(len(p)); a[o]=np.maximum.accumulate(np.minimum(1,p[o]*(len(p)-np.arange(len(p))))) ; return a
reg=read(REG); mat=read(MAT); ids=[r['variant_id'] for r in reg]; pos=sorted(set((int(r['position_1']),int(r['position_2'])) for r in reg)); rmap={r['variant_id']:r for r in reg}
Y=np.array([[float(rmap[r['variant_id']]['Y_mean']) for r in mat if (int(rmap[r['variant_id']]['position_1']),int(rmap[r['variant_id']]['position_2']))==pp] for pp in pos])
S=np.array([[[float(r[m]) for r in mat if (int(rmap[r['variant_id']]['position_1']),int(rmap[r['variant_id']]['position_2']))==pp] for m in MODELS] for pp in pos])
assert Y.shape==(253,9) and S.shape==(253,6,9)
PA=np.array([x[0] for x in PAIRS]); PB=np.array([x[1] for x in PAIRS])
ms=np.sign(S[:,:,PA]-S[:,:,PB]).astype(np.int8); es=np.sign(Y[:,PA]-Y[:,PB]).astype(np.int8)
obs=.5+.5*np.einsum('pk,pmk->m',es,ms)/(253*36)
def top(y,s):
    et=y==y.max(axis=1,keepdims=True); mt=s==s.max(axis=2,keepdims=True)
    ov=np.einsum('pj,pmj->pm',et.astype(float),mt.astype(float)); return (ov/(et.sum(1)[:,None]*mt.sum(2))).mean(0)
obs_top=top(Y,S)
# exact 9! test and slow/vectorized parity on identical streams
perms=np.asarray(list(itertools.permutations(range(9))),dtype=np.uint8); assert perms.shape==(362880,9) and np.unique(perms,axis=0).shape[0]==362880
syn=np.arange(9.)
assert abs((np.sign(syn[perms][:,0]-syn[perms][:,1]).mean()+1)/2-.5)<1e-12
assert abs((np.sign(syn[perms][:,8]-syn[perms][:,0]).mean()+1)/2-.5)<1e-12
rng=np.random.Generator(np.random.PCG64(26100202)); test_ids=rng.integers(0,len(perms),size=(100,253),dtype=np.int32)
def slow(ids):
    e=[]; t=[]
    for row in ids:
        yp=np.take_along_axis(Y,perms[row],axis=1); se=np.sign(yp[:,PA]-yp[:,PB]); e.append(.5+.5*np.einsum('pk,pmk->m',se,ms)/(253*36)); t.append(top(yp,S))
    return np.array(e),np.array(t)
def vec(ids):
    yp=np.take_along_axis(Y[None,:,:],perms[ids],axis=2); se=np.sign(yp[:,:,PA]-yp[:,:,PB]); e=.5+.5*np.einsum('bpk,pmk->bm',se,ms,optimize=True)/(253*36)
    et=yp==yp.max(axis=2,keepdims=True); mt=S==S.max(axis=2,keepdims=True); ov=np.einsum('bpj,pmj->bpm',et.astype(float),mt.astype(float),optimize=True); t=(ov/(et.sum(2)[:,:,None]*mt.sum(2)[None,:,:])).mean(1); return e,t
sv,st=slow(test_ids); vv,vt=vec(test_ids); assert np.allclose(sv,vv,atol=1e-12,rtol=0) and np.allclose(st,vt,atol=1e-12,rtol=0)
OUT.joinpath('04_statistics/within_pair').mkdir(parents=True,exist_ok=True); OUT.joinpath('04_statistics/top1').mkdir(parents=True,exist_ok=True); OUT.joinpath('05_results').mkdir(parents=True,exist_ok=True); OUT.joinpath('statistics_engine').mkdir(parents=True,exist_ok=True)
np.save(OUT/'statistics_engine/PERMUTATION_TABLE_9.npy',perms); psha=hashlib.sha256((OUT/'statistics_engine/PERMUTATION_TABLE_9.npy').read_bytes()).hexdigest()
R=100000; C=1000; n=np.empty((R,6)); nt=np.empty((R,6)); h=hashlib.sha256(); rng=np.random.Generator(np.random.PCG64(26100202))
for a in range(0,R,C):
    ids0=rng.integers(0,len(perms),size=(C,253),dtype=np.int32); h.update(ids0.tobytes(order='C')); n[a:a+C],nt[a:a+C]=vec(ids0)
np.savez_compressed(OUT/'04_statistics/within_pair/DNV_PAIRWISE_NULL_100K.npz',null=n,models=MODELS,seed=26100202,stream_sha256=h.hexdigest())
np.savez_compressed(OUT/'04_statistics/top1/DNV_TOP1_NULL_100K.npz',null=nt,models=MODELS,seed=26100202,stream_sha256=h.hexdigest())
np.save(OUT/'statistics_engine/PERMUTATION_TABLE_9.npy',perms)
def summary(ob,x):
    raw=(1+(x>=ob).sum(0))/(R+1); return raw,holm(raw)
pp,pph=summary(obs,n); tp,tph=summary(obs_top,nt)
rows=[]
for i,m in enumerate(MODELS): rows.append({'model':m,'rho':spearmanr(S[:,i,:].ravel(),Y.ravel()).statistic,'pairwise':obs[i],'pairwise_raw_p':pp[i],'pairwise_holm_p':pph[i],'top1':obs_top[i],'top1_raw_p':tp[i],'top1_holm_p':tph[i],'pairwise_null_mean':n[:,i].mean(),'pairwise_null_sd':n[:,i].std(ddof=1),'pairwise_null_2.5':np.quantile(n[:,i],.025),'pairwise_null_97.5':np.quantile(n[:,i],.975)})
with open(OUT/'05_results/FINAL_DNV_CALIBRATION.csv','w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with open(OUT/'statistics_engine/PERMUTATION_STREAM_MANIFEST.json','w') as f: json.dump({'seed':26100202,'bit_generator':'PCG64','R':R,'chunk_size':C,'permutation_table_sha256':psha,'stream_sha256':h.hexdigest(),'slow_reference':'PASS','nine_factorial':'PASS'},f,indent=2)
with open(OUT/'statistics_engine/POSITION_PAIR_ORDER.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow(['position_pair_id','position_1','position_2']);w.writerows([[f'P{a}_P{b}',a,b] for a,b in pos])
print(json.dumps({'obs':obs.tolist(),'top1':obs_top.tolist(),'null_means':n.mean(0).tolist(),'stream_sha256':h.hexdigest()},indent=2))
