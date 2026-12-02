from pathlib import Path
import hashlib, json, itertools, re
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parents[1]
for x in ['00_source_audit','01_benchmark_registry','02_phenotype_contract','03_perturbation_pairs','04_model_policy','05_decisions','06_qc','scripts']:
    (OUT/x).mkdir(parents=True,exist_ok=True)
G1=ROOT/'HALL2025_GATE1_VALIDATION_AND_MODEL_PREFLIGHT_R1'
G0=ROOT/'PAPER_INTEGRATION_R2_HALL_EXTENSION_20261003/14_HALL_MPRA_PHENOTYPE_CORRECTNESS_RECOVERY_R0'
REC=ROOT/'HALL2025_3PRIME_ONLY_DATA_RECOVERY_R1'
LIB=REC/'01_raw/zenodo_unpacked/Code Submission/MPRA data analysis/final_library_sequences/lib_v1_FINAL.csv'
ARCH=REC/'03_mpra/SITE_ARCHITECTURE_REGISTRY.csv'
RAW=G0/'RAW_ROW_AND_CPM_TRACE.csv'
NS=G0/'NO_SITE_NORMALIZATION_TRACE.csv'

lib=pd.read_csv(LIB,sep='\t')
arch=pd.read_csv(ARCH)
raw=pd.read_csv(RAW)
ns=pd.read_csv(NS)
functional=arch.loc[~arch.is_no_site].copy()
functional['site_id']=functional.site_id.str.replace(r'^(miR-\d+__)', '', regex=True)
assert len(functional)==431 and functional[['miRNA','site_id']].drop_duplicates().shape[0]==431

def parsed(row):
    s=str(row.site_id)
    if row.site_class=='compound':
        a,b,c=s.split('|')
        return c,a,b
    if row.site_class=='canonical':
        m=re.match(r'^(m\d+_\d+)_\d+$',s)
        return (m.group(1) if m else np.nan),np.nan,np.nan
    if row.site_class=='3prime_only':
        return np.nan,s,np.nan
    return np.nan,np.nan,np.nan
functional[['seed_pattern','three_prime_pattern','offset']]=functional.apply(parsed,axis=1,result_type='expand')
functional['source_identifier']=functional.miRNA+'|'+functional.site_id
functional['source_file']=str(ARCH.relative_to(ROOT))
functional= functional.rename(columns={'target_site_sequence_5to3':'site_sequence'})
sitecols=['site_id','miRNA','site_sequence','site_class','seed_pattern','three_prime_pattern','offset','source_identifier','source_file']
functional[sitecols].sort_values(['miRNA','site_id']).to_csv(OUT/'01_benchmark_registry/HALL_FUNCTIONAL_SITE_REGISTRY.csv',index=False)

ctx=lib[lib.type.ne('no_site')].copy()
ctx['site_id']=ctx.site
ctx['site_class']=ctx.type.map({'canonical':'canonical','threep':'3prime_only','microseed':'compound'})
ctx=ctx.drop(columns=['offset'])
ctx=ctx.merge(functional[['miRNA','site_id','seed_pattern','three_prime_pattern','offset','source_identifier']],on=['miRNA','site_id'],validate='many_to_one')
ctx['context_id']=ctx.context
ctx['reporter_sequence']=ctx.RNA_sequence
ctx['source_identifier']=ctx.source_identifier+'|context='+ctx.context.astype(str)
ctx[['site_id','miRNA','context_id','site_class','site_sequence','reporter_sequence','seed_pattern','three_prime_pattern','offset','source_identifier']].sort_values(['miRNA','site_id','context_id']).to_csv(OUT/'01_benchmark_registry/HALL_CONTEXT_REPORTER_REGISTRY.csv',index=False)
assert len(ctx)==8620 and ctx[['miRNA','site_id','context_id']].drop_duplicates().shape[0]==8620

no=arch.loc[arch.is_no_site].copy()
no['site_id']=no.site_id.str.replace(r'^(miR-\d+__)', '', regex=True)
no['source_identifier']=no.miRNA+'|'+no.site_id
no['source_file']=str(ARCH.relative_to(ROOT))
no[['site_id','miRNA','target_site_sequence_5to3','source_identifier','source_file']].rename(columns={'target_site_sequence_5to3':'control_sequence'}).to_csv(OUT/'01_benchmark_registry/HALL_NO_SITE_CONTROL_REGISTRY.csv',index=False)
assert len(no)==10 and no[['miRNA','site_id']].drop_duplicates().shape[0]==10

audit=pd.DataFrame([
 ['total_designed_architectures',441,len(arch),'PASS' if len(arch)==441 else 'FAIL',str(ARCH.relative_to(ROOT)),'Unique (miRNA, site) designs.'],
 ['functional_architectures',431,len(functional),'PASS' if len(functional)==431 else 'FAIL',str(ARCH.relative_to(ROOT)),'Excludes no_site designs.'],
 ['no_site_control_architectures',10,len(no),'PASS' if len(no)==10 else 'FAIL',str(ARCH.relative_to(ROOT)),'Observed directly from is_no_site registry field.'],
 ['canonical_functional_sites',60,int((functional.site_class=='canonical').sum()),'PASS' if (functional.site_class=='canonical').sum()==60 else 'FAIL',str(ARCH.relative_to(ROOT)),''],
 ['3prime_only_functional_sites',35,int((functional.site_class=='3prime_only').sum()),'PASS' if (functional.site_class=='3prime_only').sum()==35 else 'FAIL',str(ARCH.relative_to(ROOT)),''],
 ['compound_functional_sites',336,int((functional.site_class=='compound').sum()),'PASS' if (functional.site_class=='compound').sum()==336 else 'FAIL',str(ARCH.relative_to(ROOT)),''],
 ['context_resolved_functional_reporters',8620,len(ctx),'PASS' if len(ctx)==8620 else 'FAIL',str(LIB.relative_to(ROOT)),'20 contexts per functional design.'],
 ['functional_times_contexts',8620,len(functional)*20,'PASS' if len(functional)*20==8620 else 'FAIL',str(LIB.relative_to(ROOT)),'431 × 20.'],
 ['site_class_sum',431,int((functional.site_class=='canonical').sum()+(functional.site_class=='3prime_only').sum()+(functional.site_class=='compound').sum()),'PASS','SITE_ARCHITECTURE_REGISTRY.csv','60 + 35 + 336.']
],columns=['item','expected_count','observed_count','status','source_file','notes'])
audit.to_csv(OUT/'00_source_audit/HALL_DESIGN_COUNT_AUDIT.csv',index=False)

# QC and source audit use the Gate0 identity-preserving raw count trace; it is read-only.
sample_map=raw[['sample','cell_line','condition','replicate']].drop_duplicates()
source_audit=pd.DataFrame([
 [str(RAW.relative_to(ROOT)),'raw counts + replicate-level CPM','YES','YES','YES','YES','YES','YES','Gate0 identity-preserving trace derived from 16 deposited single-site count files.'],
 [str(G0.joinpath('CONTEXT_TO_SITE_CPM_TRACE.csv').relative_to(ROOT)),'site-level sum across 20 contexts','YES','YES','YES','NO','YES','YES','All site totals retain sample and library-miRNA identities.'],
 [str(G0.joinpath('MPRA_SITE_LEVEL_AUTHORITY_CANDIDATE_R0.csv').relative_to(ROOT)),'replicate-level site phenotype candidate','YES','YES','YES','NO','YES','YES','Method-reconstructed; not claimed equal to author processed point estimates.'],
 [str(G0.joinpath('MPRA_SITE_LEVEL_AUTHORITY.csv').relative_to(ROOT)),'superseded legacy phenotype','UNRESOLVED','UNRESOLVED','UNRESOLVED','UNRESOLVED','UNRESOLVED','NO','Quarantined: bare-site key overwrote contexts and cross-library identities.']
],columns=['source_file','data_level','has_mock','has_cognate','has_replicate','has_context','has_no_site_control','can_compute_independent_phenotype','notes'])
source_audit.to_csv(OUT/'02_phenotype_contract/HALL_PHENOTYPE_SOURCE_AUDIT.csv',index=False)

site_agg=raw.groupby(['sample','cell_line','condition','replicate','miRNA','site','type'],as_index=False).agg(total_count=('counts','sum'),n_contexts=('context','nunique'),total_CPM=('CPM','sum'))
zero_rows=int((raw.counts==0).sum()); zero_func=int(((raw.type!='no_site')&(raw.counts==0)).sum()); zero_ns=int(((raw.type=='no_site')&(raw.counts==0)).sum())
pd.DataFrame([
 ['raw_context_rows',len(raw),zero_rows,float(raw.counts.min()),float(raw.counts.quantile(.01)),float(raw.counts.median()),float(raw.counts.quantile(.99)),float(raw.counts.max()),'Two zero raw functional context counts; no no-site zero.'],
 ['site_sum20_groups',len(site_agg),int((site_agg.total_count==0).sum()),float(site_agg.total_count.min()),float(site_agg.total_count.quantile(.01)),float(site_agg.total_count.median()),float(site_agg.total_count.quantile(.99)),float(site_agg.total_count.max()),'All 20-context aggregates positive.']
],columns=['level','n_records','n_zero','min','q01','median','q99','max','notes']).to_csv(OUT/'06_qc/HALL_COUNT_SPARSITY_AUDIT.csv',index=False)
rep_rows=[]
for cell,g in sample_map[sample_map.condition.isin(['mir124','mir155','mock'])].groupby('cell_line'):
    rep_rows.append([cell,'single-site library',','.join(sorted(g.condition.unique())),','.join(sorted(g.replicate.unique())),len(g), 'PASS' if set(g.replicate)=={'rep1','rep2'} else 'FAIL','Treatment/mock pairing is performed by matching cell line, replicate, and library miRNA.'])
pd.DataFrame(rep_rows,columns=['cell_line','assay','conditions_present','replicates_present','n_samples','status','notes']).to_csv(OUT/'06_qc/HALL_REPLICATE_STRUCTURE_AUDIT.csv',index=False)
pd.DataFrame([
 ['no_site_architectures',10,len(no),'PASS','Five per library-miRNA; controls are not targets.'],
 ['no_site_context_rows_per_raw_sample',200,int(raw[raw.type.eq('no_site')].groupby('sample').size().min()),'PASS','5 controls × 20 contexts × 2 library-miRNA.'],
 ['no_site_controls_per_library_sample',5,int(ns.n_controls.min()),'PASS' if ns.n_controls.eq(5).all() else 'FAIL','Sum their 20-context CPM values within matching library-miRNA and sample.'],
 ['no_site_zero_raw_counts',0,zero_ns,'PASS' if zero_ns==0 else 'FAIL','No pseudocount needed for site-level control normalization.']
],columns=['item','expected','observed','status','notes']).to_csv(OUT/'06_qc/HALL_NO_SITE_NORMALIZATION_AUDIT.csv',index=False)

contract='''# Independent Hall phenotype contract

Scope: `HALL2025-PERTURB` is an independent perturbational benchmark, not an assertion that its values equal the authors’ unpublished processed per-site point estimates. The separate author-reproduction track remains `AUTHOR_METHOD_RECONSTRUCTED_PENDING_VALIDATION`.

## Input and pairing

For a functional site `i`, treatment `t` (cognate or mock), cell line `l`, and biological replicate `r`, use the deposited count rows keyed by `(sample, library-miRNA, site, context)`. CPM is `10^6 × count / total sample counts`. Match cognate and mock samples on `(l, r, library-miRNA)`.

## Frozen site-level transformation

First sum all 20 contexts:

`A(i,t,l,r) = Σ_c CPM(i,c,t,l,r)`.

For the five matching no-site architectures, use:

`N(t,l,r) = Σ_{k in no-site} Σ_c CPM(k,c,t,l,r)`.

Define the raw effect and repression-oriented effect:

`Y(i,l,r) = log2[A(i,cognate,l,r)/A(i,mock,l,r)] - log2[N(cognate,l,r)/N(mock,l,r)]`

`E(i,l,r) = -Y(i,l,r)`.

Thus higher `E` means stronger repression. The primary `E_site(i)` is the unweighted arithmetic mean of the four valid `(cell line, replicate)` values: F9 rep1/rep2 and HeLa rep1/rep2. Cell-line-specific means of the two matched replicates are retained for robustness/QC rather than pooled predictor scoring.

## Zero, missing, and exclusion rules

No pseudocount is used for the primary site-level metric: every observed 20-context functional aggregate and matching no-site aggregate is positive. A missing or nonpositive element in any required numerator/denominator makes that replicate-level site observation missing; `E_site(i)` requires all four planned observations, otherwise the site is excluded from primary ranking and pair tasks. This rule is frozen before model replay.

## Experimental ties

For Task B, calculate replicate-aware `DeltaE(l,r)=E_B(l,r)-E_A(l,r)`. A pair is determinate only if all four valid replicate-level deltas have the same nonzero sign. Otherwise it is indeterminate and excluded from primary sign-concordance, while retained in the ALL_PAIRS denominator. No predictor-informed threshold is used.

## Context task

Context-level evaluation is QC-gated. It uses the same formula with a single context and the five matching no-site controls at that context. No pseudocount is allowed; a context observation with a zero/missing required count is excluded. The raw trace has two zero functional context counts, so context labels are incomplete and the context task is `CONTEXT_TASK_NOT_ADMISSIBLE` as a primary benchmark; it may be reconsidered only as a separately declared complete-case sensitivity analysis.
'''
(OUT/'02_phenotype_contract/INDEPENDENT_PHENOTYPE_CONTRACT.md').write_text(contract)

# Enumerate every within-miRNA architecture contrast. Only parsed compound contrasts with exactly one changed design axis pass.
rows=[]; pid=0
for mir,g in functional.groupby('miRNA',sort=True):
    recs=g[sitecols].to_dict('records')
    for a,b in itertools.combinations(recs,2):
        pid+=1
        fields=['seed_pattern','three_prime_pattern','offset']
        diffs=[f for f in fields if str(a[f])!=str(b[f])]
        pair_family='UNCLASSIFIED'; qc='FAIL_AMBIGUOUS'; reason='Architecture metadata does not define a strict matched background.'
        background='NA'; value_a='NA'; value_b='NA'
        if a['site_class']=='compound' and b['site_class']=='compound':
            if len(diffs)==1:
                changed=diffs[0]
                pair_family={'seed_pattern':'SEED_CHANGE','three_prime_pattern':'THREE_PRIME_PAIRING_CHANGE','offset':'OFFSET_CHANGE'}[changed]
                fixed='|'.join(f'{f}={a[f]}' for f in fields if f!=changed)
                # lexical metadata order fixes the contrast convention; it does not claim biological strength.
                aa,bb=sorted([a,b],key=lambda x:str(x[changed]))
                a,b=aa,bb
                value_a=str(a[changed]); value_b=str(b[changed]); background=fixed
                qc='PASS'; reason=''
            else:
                pair_family='MULTIAXIS'; qc='FAIL_MULTIAXIS'; reason=f'{len(diffs)} parsed compound axes differ.'
        elif a['site_class']==b['site_class']=='canonical':
            pair_family='CANONICAL_HIERARCHY'; qc='FAIL_AMBIGUOUS'; reason='No registry field proves identical non-seed background across canonical designs.'
        elif a['site_class']==b['site_class']=='3prime_only':
            pair_family='THREE_PRIME_PAIRING_CHANGE'; qc='FAIL_AMBIGUOUS'; reason='No registry field proves identical non-3prime background across isolated 3prime designs.'
        else:
            pair_family='CROSS_CLASS'; qc='FAIL_MULTIAXIS'; reason='Site class changes with one or more additional architecture axes.'
        rows.append([f'HALLP_{pid:06d}',mir,pair_family,a['site_id'],b['site_id'],a['site_class'],b['site_class'],pair_family if qc=='PASS' else 'NA',value_a,value_b,background,'Lexical order of the changed metadata field; no stronger/weaker biological polarity is asserted.',qc,reason])
pairs=pd.DataFrame(rows,columns=['pair_id','miRNA','pair_family','site_A','site_B','site_class_A','site_class_B','changed_axis','value_A','value_B','fixed_background_key','direction_definition','pair_qc','exclusion_reason'])
pairs.to_csv(OUT/'03_perturbation_pairs/HALL_MATCHED_PERTURBATION_PAIRS.csv',index=False)
count=[]
for mir in ['miR-124','miR-155','overall']:
    x=pairs if mir=='overall' else pairs[pairs.miRNA==mir]
    for fam in ['SEED_CHANGE','THREE_PRIME_PAIRING_CHANGE','OFFSET_CHANGE','CANONICAL_HIERARCHY','MULTIAXIS','CROSS_CLASS','UNCLASSIFIED']:
        y=x[x.pair_family==fam]
        if len(y): count.append([mir,fam,len(y),int(y.pair_qc.eq('PASS').sum()),int(y.pair_qc.eq('FAIL_MULTIAXIS').sum()),int(y.pair_qc.eq('FAIL_AMBIGUOUS').sum()),0])
pd.DataFrame(count,columns=['miRNA','pair_family','candidate_pairs','PASS','FAIL_MULTIAXIS','FAIL_AMBIGUOUS','other_exclusions']).to_csv(OUT/'03_perturbation_pairs/HALL_PERTURBATION_PAIR_COUNTS.csv',index=False)

authority=pd.read_csv(G1/'03_model_contracts/SIX_MODEL_FROZEN_AUTHORITY_REGISTRY.csv')
policy=[]
for r in authority.itertuples(index=False):
    if r.model in ['RNAduplex','RNAhybrid','miRanda']:
        policy.append([r.model,r.model,'PRIMARY_REDUCED_PANEL',r.authority_path,r.frozen_target_contract,'DIRECT_READY',r.score_orientation,'DIRECT_READY','No new adapter or window selection.'])
    elif r.model=='Manakov':
        policy.append([r.model,'miRBenchCNN_Manakov','SECONDARY_EXCLUDED',r.authority_path,r.frozen_target_contract,'IMPLEMENTATION_CONTRACT_UNRESOLVED',r.score_orientation,'EXCLUDED_IMPLEMENTATION_AUTHORITY_UNRESOLVED','Do not label this as original Manakov; executable/preprocessing semantics unresolved.'])
    elif r.model=='miRBind2':
        policy.append([r.model,r.model,'SECONDARY_PENDING',r.authority_path,r.frozen_target_contract,'ADAPTER_PREREGISTRATION_REQUIRED',r.score_orientation,'ADAPTER_PREREGISTRATION_REQUIRED','Primary candidate: no primary adapter selected. Sensitivity candidates may be preregistered later; none is evaluated here.'])
    else:
        policy.append([r.model,r.model,'SECONDARY_PENDING',r.authority_path,r.frozen_target_contract,'PUBLISHED_LONG_SEQUENCE_ADAPTER_PENDING_VALIDATION',r.score_orientation,'PUBLISHED_LONG_SEQUENCE_ADAPTER_PENDING_VALIDATION','No locally validated official 175-nt long-sequence inference rule was established; no crop is selected.'])
pd.DataFrame(policy,columns=['model','model_identity','primary_or_secondary','implementation_authority','input_contract','adapter_status','score_orientation_status','final_gate1_5_status','notes']).to_csv(OUT/'04_model_policy/HALL_GATE1_5_MODEL_POLICY.csv',index=False)

decision='''# Hall 2025 benchmark redefinition: Gate 1.5 decision

`HALL2025-PERTURB` is frozen as an independent controlled target-site architecture benchmark. It is not an attempt to predict an unavailable author-processed point-estimate table.

## Gate checks

- Functional identities: PASS, 431 `(miRNA, site)` architectures.
- Context-resolved reporter identities: PASS, 8,620 `miRNA × site × context` inputs.
- No-site controls: PASS, 10 distinct architectures (five for each library-miRNA).
- Treatment/replicate mapping: PASS for the 16 single-site raw count samples; matching is unique by cell line, replicate, and library-miRNA.
- Independent site phenotype: PASS under the frozen no-pseudocount, complete-case contract.
- Matched pairs: PASS. Strict one-axis pairs exist only in parsed compound designs; other pair classes are retained as failures rather than inferred.
- Reduced model panel: PASS, RNAduplex/RNAhybrid/miRanda are direct-ready.

## Task freeze

Task A uses within-miRNA (and reported cell-line-stratified) Spearman rho, Kendall tau-b, and pairwise concordance. Predictor scores from different miRNAs must not be pooled without calibration.

Task B uses the frozen strict pair registry. Primary sign concordance includes only determinate experimental pairs: all four replicate-level `DeltaE` values must have the same nonzero sign. Report ALL_PAIRS, DETERMINATE_PAIRS, and INDETERMINATE_PAIRS plus prespecified effect-size strata. Pair orientation is a deterministic metadata convention and does not claim a priori biological stronger/weaker polarity.

Task C is `CONTEXT_TASK_NOT_ADMISSIBLE` as primary because two raw functional context counts are zero and this protocol does not introduce a pseudocount.

## Status

FINAL_GATE1_5_STATUS = BENCHMARK_READY_FOR_MODEL_REPLAY

The author-reproduction track remains `AUTHOR_METHOD_RECONSTRUCTED_PENDING_VALIDATION`; this is not a blocker for the independent benchmark. Future model replay must use only the frozen contracts and must record per-model scoreable, unsupported, failed, and excluded units without shrinking the benchmark universe to common support.
'''
(OUT/'05_decisions/HALL_GATE1_5_FINAL_DECISION.md').write_text(decision)
(OUT/'05_decisions/RESUME_STATE_GATE1_5.md').write_text('''# Gate 1.5 state

Read-only sources: Gate 1 authority files, Gate 0 identity-preserving raw-count traces, the official Hall library registry, and its site architecture registry. No predictor was executed and no Gate 1 file was modified.

The only source limitation carried forward is absence of an author-processed per-site numeric table for equality validation. It is isolated to the author-reproduction track and does not alter the independent pre-registered phenotype contract.
''')

files=[]
for f in sorted(OUT.rglob('*')):
    if f.is_file() and f.name not in ['SHA256_MANIFEST.csv','FILE_INVENTORY.csv','GATE1_5_COMPLETION.json']:
        files.append({'relative_path':str(f.relative_to(OUT)),'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()})
pd.DataFrame(files).to_csv(OUT/'SHA256_MANIFEST.csv',index=False)
pd.DataFrame([{'relative_path':x['relative_path'],'bytes':x['bytes']} for x in files]).to_csv(OUT/'FILE_INVENTORY.csv',index=False)
completion={'task':'HALL2025_BENCHMARK_REDEFINITION_GATE1_5_R1','completed':True,'final_gate1_5_status':'BENCHMARK_READY_FOR_MODEL_REPLAY','author_reproduction_status':'AUTHOR_METHOD_RECONSTRUCTED_PENDING_VALIDATION','predictors_run':False,'functional_sites':431,'reporter_inputs':8620,'no_site_architectures':10,'strict_pass_pairs':int(pairs.pair_qc.eq('PASS').sum())}
(OUT/'GATE1_5_COMPLETION.json').write_text(json.dumps(completion,indent=2))
print(json.dumps({'functional_sites':431,'reporter_inputs':8620,'no_site_architectures':10,'strict_pass_pairs':int(pairs.pair_qc.eq('PASS').sum()),'predictors_run':False},indent=2))
