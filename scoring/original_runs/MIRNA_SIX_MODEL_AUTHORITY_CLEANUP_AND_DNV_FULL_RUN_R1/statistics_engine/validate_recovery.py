import csv, json, time
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from weighted_spearman import SpearmanPlan

OUT = Path(__file__).resolve().parent.parent
ROOT = OUT.parent
def read(p):
    with open(p) as f:
        return list(csv.DictReader(f))

reg = {r['variant_id']:r for r in read(ROOT/'MIRNA_MISFIT_DNV_DATA_RECOVERY_AND_PROTOCOL_FREEZE_R1/02_registry/dnv_registry.csv')}
mat = read(OUT/'03_dnv_scores/frozen/DNV_SCORE_MATRIX_FROZEN.csv')
models = list(mat[0])[1:]
pairs = sorted({(int(r['position_1']),int(r['position_2'])) for r in reg.values()})
groups = [[r for r in mat if (int(reg[r['variant_id']]['position_1']),int(reg[r['variant_id']]['position_2'])) == pair] for pair in pairs]
y = np.array([[float(reg[r['variant_id']]['Y_mean']) for r in g] for g in groups])
s = np.array([[[float(r[m]) for r in g] for m in models] for g in groups])
a,b = np.triu_indices(9,1)
es = np.sign(y[:,a]-y[:,b]).astype(np.int8)
ms = np.sign(s[:,:,a]-s[:,:,b]).astype(np.int8)
old = .5 + .5*np.einsum('pk,pmk->m',es,ms)/9108
correct = .5 + .5*np.einsum('pk,pmk->m',es.astype(np.int64),ms.astype(np.int64))/9108
scalar = np.array([np.mean([.5+.5*int(es[p,k])*int(ms[p,m,k]) for p in range(253) for k in range(36)]) for m in range(6)])
assert np.allclose(correct,scalar,atol=1e-12,rtol=0)
null = np.load(OUT/'04_statistics/within_pair/DNV_PAIRWISE_NULL_100K.npz')['null']
table = np.load(OUT/'statistics_engine/PERMUTATION_TABLE_9.npy')
rng = np.random.Generator(np.random.PCG64(26100202))
ix = rng.integers(0,len(table),size=(1000,253),dtype=np.int32)[:100]
yp = np.take_along_axis(y[None,:,:],table[ix],axis=2)
se = np.sign(yp[:,:,a]-yp[:,:,b])
reference_null = .5+.5*np.einsum('bpk,pmk->bm',se,ms.astype(np.float64))/9108
assert np.allclose(reference_null,null[:100],atol=1e-12,rtol=0)
# Weighted-rank validation on real DNV plus tied SNV-sized synthetic data.
x = -s.transpose(1,0,2).reshape(6,-1)
plan = SpearmanPlan(x,y.ravel())
rng = np.random.default_rng(26100301)
node = np.array([np.bincount(rng.integers(0,23,23),minlength=23) for _ in range(10000)])
pair = np.array(pairs)-1
weights = np.repeat(node[:,pair[:,0]]*node[:,pair[:,1]],9,axis=1)
t = time.perf_counter()
result = np.concatenate([plan.evaluate(weights[i:i+100]) for i in range(0,10000,100)])
elapsed = time.perf_counter()-t
literal = np.array([[spearmanr(np.repeat(v,w),np.repeat(y.ravel(),w)).statistic for v in x] for w in weights[:100]])
error = float(np.max(np.abs(result[:100]-literal)))
assert error <= 1e-12
assert np.all(weights.sum(1)<=2277)
synthetic = np.random.default_rng(99).integers(0,8,(7,69))
sw = np.repeat(node[:100],3,axis=1)
got = SpearmanPlan(synthetic[:6],synthetic[6]).evaluate(sw)
want = np.array([[spearmanr(np.repeat(v,w),np.repeat(synthetic[6],w)).statistic for v in synthetic[:6]] for w in sw])
assert np.allclose(got,want,atol=1e-12,rtol=0)
rows = [dict(model=m,old_absolute_observed=old[i],correct_absolute_observed=correct[i],old_common_complement=1-old[i],correct_common_observed=1-correct[i]) for i,m in enumerate(models)]
dest = OUT/'04_statistics/recovery_diagnostics'
dest.mkdir(exist_ok=True)
with open(dest/'E2_OVERFLOW_DIAGNOSIS.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
report = dict(status='COMMON_E2_ALGEBRAIC_QC_FAIL',root_cause='int8 einsum accumulator overflow in frozen observed statistic; permutation null uses floating point',dnv_weighted_literal_max_error=error,dnv_bootstrap_10000_seconds=elapsed,valid_B=int(np.isfinite(result).all(1).sum()),null_first_100_verified=True,SNV_sized_synthetic_parity=True,real_SNV_parity='NOT_RUN',authority_warning='Prior WT table uses superseded Manakov artifact without verifiable fresh WT provenance; not repaired here')
with open(dest/'RECOVERY_DIAGNOSTICS.json','w') as f: json.dump(report,f,indent=2)
print(json.dumps(report,indent=2))
print(rows)
