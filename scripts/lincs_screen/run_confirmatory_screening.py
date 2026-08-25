from __future__ import annotations

import argparse, csv, hashlib, json, math, os, platform, shutil, sys, time, traceback
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np

csv.field_size_limit(100_000_000)
ROOT=Path("<USER_HOME>/Documents/\u4e2d\u533b\u76ae\u80a4/Skin_Aging_TCM_Transcriptome")
EXP=ROOT/"90_pre_lincs_compound_expansion"
P2=EXP/"2026-08-14_stage02_LINCS_coverage_audit"
P3A=EXP/"2026-08-14_stage03A_perturbational_protocol_freeze"
RES=EXP/"2026-08-14_stage03B_preflight"/"resolution_01_level5_download_recovery"
AMEND=EXP/"2026-08-15_stage03A_amendment01_full_gene_space"
R2=AMEND/"resolution_02_zero_weight_rule"
BLOCKED=EXP/"2026-08-15_stage03B_confirmatory_screening"
OUT=BLOCKED/"execution_v2_full_12328_gene_space"
WORK=OUT/"_work_incomplete"
QUERY_DIR=ROOT/"27_phase3_input"
GCTX=EXP/"2026-08-14_stage03B_preflight"/"source_data"/"GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx"
RANDOM=RES/"11_random_signature_master.csv"
EXPECTED_GCTX="1f31891cc7138205688f9d1f2282004517c9e61a14c1c3d64a241b7582976a2e"
EXPECTED_RANDOM="dc29c381670696fc100aaceb682f9f51717360358bea3ad1994bb971b8474134"
SEED=20260814

def now(): return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")
def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        while b:=f.read(16*1024*1024): h.update(b)
    return h.hexdigest()
def read(p):
    with Path(p).open("r",encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def write(p,rows,fields=None):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    if fields is None: fields=list(rows[0]) if rows else []
    with p.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore");w.writeheader();w.writerows(rows)
def dec(x): return float(x)
def qtile(a,q): return float(np.quantile(np.asarray(a,float),q))
def iqr(a): return qtile(a,.75)-qtile(a,.25)
def bh(pvals):
    p=np.asarray(pvals,float); n=len(p); order=np.argsort(p); q=np.empty(n); cur=1.0
    for rank_i in range(n-1,-1,-1):
        idx=order[rank_i]; cur=min(cur,p[idx]*n/(rank_i+1)); q[idx]=min(cur,1.0)
    return q.tolist()
def normalized_weights(up_idx,down_idx,raw=None):
    if raw is None:
        wu=np.full(len(up_idx),.5/len(up_idx)); wd=np.full(len(down_idx),-.5/len(down_idx))
    else:
        vals=np.asarray(raw,float); pos=vals>0; neg=vals<0
        wu=.5*np.abs(vals[pos])/np.abs(vals[pos]).sum(); wd=-.5*np.abs(vals[neg])/np.abs(vals[neg]).sum()
    return np.asarray(list(up_idx)+list(down_idx),np.int32),np.asarray(list(wu)+list(wd),np.float32)
def score_profiles(Z,idx,w):
    z=Z[:,idx].astype(np.float64,copy=False); wf=w.astype(np.float64,copy=False)
    den=np.sqrt(np.sum(wf*wf)*np.sum(z*z,axis=1)); out=-(z@wf)/den
    if not np.isfinite(out).all(): raise RuntimeError("non-finite profile score")
    return out
def random_score_matrix(Z,inds,weights,max_elements=12_000_000):
    inds=np.asarray(inds,np.int32); weights=np.asarray(weights,np.float32); nrep,n=inds.shape
    block=max(1,min(nrep,max_elements//max(1,Z.shape[0]*n))); out=np.empty((nrep,Z.shape[0]),np.float64)
    for start in range(0,nrep,block):
        stop=min(nrep,start+block); ii=inds[start:stop]; ww=weights[start:stop].astype(np.float64)
        g=np.take(Z,ii,axis=1).astype(np.float64,copy=False) # profile x block x gene
        num=np.einsum("pbg,bg->bp",g,ww,optimize=True)
        zn=np.sum(g*g,axis=2).T; wn=np.sum(ww*ww,axis=1)[:,None]
        out[start:stop]=-num/np.sqrt(wn*zn)
    if not np.isfinite(out).all(): raise RuntimeError("non-finite random score")
    return out
def verify_manifest(label,base,manifest):
    out=[]
    for r in read(manifest):
        rel=r.get("relative_or_external_path") or r.get("absolute_path") or r.get("file")
        if r.get("scope")=="FROZEN_EXTERNAL_INPUT" or r.get("absolute_path"): p=Path(rel)
        else: p=Path(base)/rel
        actual=sha(p) if p.is_file() else "MISSING"; expected=r["sha256"].lower()
        out.append({"gate_group":label,"item":str(rel),"expected":expected,"observed":actual,"status":"PASS" if actual==expected else "FAIL"})
    return out
def toy_tests():
    widx,w=normalized_weights([0,1],[2,3]); Z=np.array([[-1,-1,1,1],[1,1,-1,-1],[1,-1,1,-1]],float)
    s=score_profiles(Z,widx,w)
    assert np.allclose(s,[1,-1,0]); assert np.median([-.5,.1,.2])==.1 and max([-.5,.1,.2])==.2
    assert math.isclose((1+0)/(1+1000),1/1001); assert np.allclose(bh([.01,.02,.5]),[.03,.03,.5])
    vals=np.array([1.,0.,-2.]); assert list(np.where(vals>0)[0])==[0] and list(np.where(vals<0)[0])==[2] and list(np.where(vals==0)[0])==[1]
    print("TOY_TESTS_PASS")

def input_gate():
    gates=[]
    gates+=verify_manifest("PHASE2",P2,P2/"17_freeze_manifest_sha256.csv")
    gates+=verify_manifest("PHASE3A_ORIGINAL",P3A,P3A/"17_freeze_manifest_sha256.csv")
    gates+=verify_manifest("PREFLIGHT_RESOLUTION",RES,RES/"16_resolution_freeze_manifest_sha256.csv")
    gates+=verify_manifest("AMENDMENT_FINAL_35",AMEND,R2/"amendment01_final_freeze_manifest_sha256.csv")
    gh,rh=sha(GCTX),sha(RANDOM)
    gates.extend([
        {"gate_group":"SPECIAL_HASH","item":"GCTX","expected":EXPECTED_GCTX,"observed":gh,"status":"PASS" if gh==EXPECTED_GCTX else "FAIL"},
        {"gate_group":"SPECIAL_HASH","item":"RANDOM_MASTER","expected":EXPECTED_RANDOM,"observed":rh,"status":"PASS" if rh==EXPECTED_RANDOM else "FAIL"},
    ])
    comps=read(P3A/"02_primary_exact_compound_set.csv"); pri=read(P3A/"03_primary_aging_signature_set.csv")
    loc=read(RES/"08_381_signature_matrix_location.csv"); ctx={(r['pert_id'],r['cell'],r['dose'],r['time']) for r in loc}
    genes=read(AMEND/"03_full_12328_gene_universe.csv"); compat=read(R2/"random_signature_compatibility_after_zero_rule.csv"); zeros=read(R2/"zero_weight_gene_audit.csv")
    rc=sum(1 for _ in RANDOM.open("r",encoding="utf-8-sig"))-1
    checks=[("compounds",6,len(comps)),("primary_queries",16,len(pri)),("profiles",381,len(loc)),("contexts",341,len(ctx)),("genes",12328,len(genes)),("random_signatures",16000,rc),("compatible_queries",16,sum(r['compatibility']=='PASS' for r in compat)),("zero_audit_genes",2,len(zeros))]
    for name,exp,obs in checks:gates.append({"gate_group":"COUNT","item":name,"expected":exp,"observed":obs,"status":"PASS" if exp==obs else "FAIL"})
    zero_ok={r['gene_symbol'] for r in zeros}=={"EIF1AY","HP"} and all(r['classification']=="ZERO_WEIGHT_AUDIT_ONLY" and r['included_score']=="NO" for r in zeros)
    gates.append({"gate_group":"ZERO_RULE","item":"EIF1AY_HP_audit_only","expected":"PASS","observed":"PASS" if zero_ok else "FAIL","status":"PASS" if zero_ok else "FAIL"})
    prior=read(BLOCKED/"01_final_input_integrity_check.csv")
    prior_zero=not any((BLOCKED/f).exists() for f in ["04_profile_level_real_scores.csv","08_random_profile_score_summary.csv","10_empirical_p_and_BH_FDR.csv","11_candidate_tier_assignments.csv"])
    gates.append({"gate_group":"PRE_SCORE_STATUS","item":"prior_scores_p_fdr_tier_ranking","expected":0,"observed":0 if prior_zero else "NONZERO_OUTPUT_PRESENT","status":"PASS" if prior_zero else "FAIL"})
    write(OUT/"01_final_input_gate.csv",gates)
    if any(r['status']!='PASS' for r in gates): raise RuntimeError("PHASE3B_EXECUTION_BLOCKED_INPUT_INTEGRITY_FAILURE")
    return comps,pri,loc,genes

def query_spec(p,by_symbol,by_entrez):
    qid=p['query_id']; q=json.loads((QUERY_DIR/f"{qid}.json").read_text(encoding="utf-8"))
    if 'upGenes' in q:
        up=[by_symbol[g] for g in dict.fromkeys(q['upGenes']) if g in by_symbol]; down=[by_symbol[g] for g in dict.fromkeys(q['dnGenes']) if g in by_symbol]
        idx,w=normalized_weights([by_entrez[e] for e in up],[by_entrez[e] for e in down]); mode='geneSet'; zero=[]
    else:
        pairs=[(by_symbol[g],float(v)) for g,v in zip(q['genes'],q['vals']) if g in by_symbol]
        pos=[(e,v) for e,v in pairs if v>0]; neg=[(e,v) for e,v in pairs if v<0]; zero=[e for e,v in pairs if v==0]
        idx,w=normalized_weights([by_entrez[e] for e,v in pos],[by_entrez[e] for e,v in neg],[v for e,v in pos+neg]); mode='weighted'
    if np.sum(w>0)<10 or np.sum(w<0)<10 or zero and qid!='A3_FULL': raise RuntimeError(f"query computability failure {qid}")
    return {'qid':qid,'dataset':p['source_dataset'],'mode':mode,'idx':idx,'w':w,'zero':zero}

def aggregate_context(score_vector,contexts,compound_contexts):
    ctx_values={k:float(np.median(score_vector[idxs])) for k,idxs in contexts.items()}
    comp_values={c:float(np.median([ctx_values[k] for k in keys])) for c,keys in compound_contexts.items()}
    return ctx_values,comp_values

def execute():
    start=time.time(); started=now(); comps,primary,loc,genes=input_gate()
    if WORK.exists(): raise RuntimeError("work directory already exists")
    WORK.mkdir()
    code_hash=sha(Path(__file__))
    (OUT/"FORMAL_RUN_STARTED.txt").write_text(f"formal_start={started}\nscript_sha256={code_hash}\nformal_run_number=1\n",encoding="utf-8")
    env="\n".join([f"start_time: {started}",f"command: python {Path(__file__).resolve()} --execute",f"script_sha256: {code_hash}",f"python: {sys.version}",f"numpy: {np.__version__}",f"h5py: {h5py.__version__}",f"HDF5: {h5py.version.hdf5_version}",f"platform: {platform.platform()}",f"logical_CPU: {os.cpu_count()}","thread_environment: inherited; no post-start changes","formal_run_number: 1"])+"\n"
    (OUT/"02_execution_environment.txt").write_text(env,encoding="utf-8")
    log=[]
    def note(x): log.append(f"[{now()}] {x}"); (OUT/"03_execution_log.txt").write_text("\n".join(log)+"\n",encoding="utf-8")
    note("Input gate PASS; formal scoring started.")
    gene_entrez=[r['entrez_id'] for r in genes]; by_entrez_idx={e:i for i,e in enumerate(gene_entrez)}; by_symbol={r['gene_symbol']:r['entrez_id'] for r in genes if r['gene_symbol']}
    meta=[]
    for r in loc:
        meta.append({'signature_id':r['signature_id'],'axis0':int(r['physical_matrix_axis0_index_zero_based']),'compound_id':r['unique_compound_id'],'compound':r['standard_name'],'pert_id':r['pert_id'],'cell':r['cell'],'dose':r['dose'],'time':r['time']})
    with h5py.File(GCTX,'r') as h:
        matrix=h['0/DATA/0/matrix']; axis=np.array([r['axis0'] for r in meta],np.int64)
        # h5py requires increasing fancy indices. Restore the exact frozen
        # manifest order after a physically sorted read.
        axis_order=np.argsort(axis)
        Z_sorted=np.asarray(matrix[axis[axis_order],:],np.float32)
        Z=np.empty_like(Z_sorted); Z[axis_order,:]=Z_sorted
    if Z.shape!=(381,12328) or not np.isfinite(Z).all(): raise RuntimeError(f"target matrix invalid {Z.shape}")
    note("Read exactly 381 frozen Level-5 profile vectors across 12,328 genes.")
    contexts=defaultdict(list)
    for i,m in enumerate(meta): contexts[(m['compound_id'],m['cell'],m['dose'],m['time'])].append(i)
    compound_contexts=defaultdict(list)
    for k in contexts: compound_contexts[k[0]].append(k)
    specs=[query_spec(p,by_symbol,by_entrez_idx) for p in primary]
    real_scores={}; profile_rows=[]; context_rows=[]; cq_rows=[]; cq_values=defaultdict(dict); context_real=[]
    for spec in specs:
        s=score_profiles(Z,spec['idx'],spec['w']); real_scores[spec['qid']]=s
        cv,compv=aggregate_context(s,contexts,compound_contexts)
        for i,m in enumerate(meta): profile_rows.append({**m,'query_id':spec['qid'],'source_dataset':spec['dataset'],'raw_reversal_score':s[i]})
        for k,v in cv.items():
            idxs=contexts[k]; vals=s[idxs]; context_rows.append({'compound_id':k[0],'compound':meta[idxs[0]]['compound'],'query_id':spec['qid'],'source_dataset':spec['dataset'],'cell':k[1],'dose':k[2],'time':k[3],'profile_count':len(idxs),'median_reversal_score':v,'IQR':iqr(vals),'positive_profile_fraction':float(np.mean(vals>0))})
            context_real.append({'compound_id':k[0],'query_id':spec['qid'],'dataset':spec['dataset'],'cell':k[1],'dose':k[2],'time':k[3],'score':v})
        for cid,v in compv.items():
            vals=[cv[k] for k in compound_contexts[cid]]; cq_values[cid][spec['qid']]=v
            cq_rows.append({'compound_id':cid,'compound':next(m['compound'] for m in meta if m['compound_id']==cid),'query_id':spec['qid'],'source_dataset':spec['dataset'],'context_count':len(vals),'median_reversal_score':v,'IQR':iqr(vals),'positive_context_fraction':float(np.mean(np.asarray(vals)>0))})
    write(WORK/"04_profile_level_real_scores.csv",profile_rows);write(WORK/"05_context_level_real_scores.csv",context_rows);write(WORK/"06_compound_by_ageing_query_scores.csv",cq_rows)
    note("Real profile/context/compound-query scores completed.")

    # Stream the frozen random master in its frozen query-major order.
    null_by_compound=defaultdict(dict); random_summary=[]; current=None; entries=[]
    def process_random(qid,entries):
        spec=next(x for x in specs if x['qid']==qid); inds=[]; ws=[]
        for r in entries:
            if r['weighted_entrez_and_value']:
                pairs=[]
                for item in r['weighted_entrez_and_value'].split('|'):
                    e,v=item.split(':',1); v=float(v)
                    if v!=0: pairs.append((e,v))
                pos=[(e,v) for e,v in pairs if v>0]; neg=[(e,v) for e,v in pairs if v<0]
                ii,ww=normalized_weights([by_entrez_idx[e] for e,v in pos],[by_entrez_idx[e] for e,v in neg],[v for e,v in pos+neg])
            else:
                up=[e for e in r['up_entrez_ids'].split('|') if e]; down=[e for e in r['down_entrez_ids'].split('|') if e]
                ii,ww=normalized_weights([by_entrez_idx[e] for e in up],[by_entrez_idx[e] for e in down])
            inds.append(ii);ws.append(ww)
        rs=random_score_matrix(Z,inds,ws)
        ctx_m=np.empty((len(entries),len(contexts))); ctx_keys=list(contexts)
        for j,k in enumerate(ctx_keys):ctx_m[:,j]=np.median(rs[:,contexts[k]],axis=1)
        for cid,keys in compound_contexts.items():
            cols=[ctx_keys.index(k) for k in keys]; null_by_compound[cid][qid]=np.median(ctx_m[:,cols],axis=1)
        random_summary.append({'query_id':qid,'random_signatures':len(entries),'profile_scores':rs.size,'mean':float(rs.mean()),'SD':float(rs.std()),'minimum':float(rs.min()),'maximum':float(rs.max()),'all_finite':'YES'})
    with RANDOM.open('r',encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if current is None:current=r['query_id']
            if r['query_id']!=current:
                process_random(current,entries);note(f"Random scoring complete: {current}");current=r['query_id'];entries=[]
            entries.append(r)
        if entries:process_random(current,entries);note(f"Random scoring complete: {current}")
    write(WORK/"08_random_profile_score_summary.csv",random_summary)
    comp_null=[]; primary_results=[]; p_rows=[]; loso_rows=[]
    comp_ids=[r['unique_compound_id'] for r in comps]
    observed=[]; upper=[];lower=[]; percent=[]; metrics={}
    for cid in comp_ids:
        qids=[s['qid'] for s in specs]; obsvals=np.array([cq_values[cid][q] for q in qids]); obs=float(np.median(obsvals)); null=np.median(np.vstack([null_by_compound[cid][q] for q in qids]),axis=0)
        for rep,v in enumerate(null,1):comp_null.append({'compound_id':cid,'replicate':rep,'null_compound_median_reversal':v})
        up=(1+int(np.sum(null>=obs)))/(1+len(null)); low=(1+int(np.sum(null<=obs)))/(1+len(null)); pct=100*(np.sum(null<obs)+.5*np.sum(null==obs))/len(null)
        observed.append(obs);upper.append(up);lower.append(low);percent.append(pct)
        los=[]
        for omit in qids:
            v=float(np.median([cq_values[cid][q] for q in qids if q!=omit]));los.append(v);loso_rows.append({'compound_id':cid,'omitted_query_id':omit,'LOQO_median_reversal':v})
        ctxvals=[r['score'] for r in context_real if r['compound_id']==cid]
        metrics[cid]={'obsvals':obsvals,'los':los,'ctx':ctxvals,'null':null}
    qu=bh(upper);ql=bh(lower)
    for i,cid in enumerate(comp_ids):
        m=metrics[cid]; name=next(r['standard_name'] for r in comps if r['unique_compound_id']==cid); posq=float(np.mean(m['obsvals']>0)); posctx=float(np.mean(np.asarray(m['ctx'])>0))
        p1=observed[i]>0 and upper[i]<.05 and qu[i]<.10 and posq>=.75 and min(m['los'])>0 and len(m['obsvals'])>=13 and posctx>=.5
        p2=observed[i]>0 and (upper[i]<.05 or percent[i]>=95) and posq>=.60 and not p1
        mimic=observed[i]<0 and lower[i]<.05 and ql[i]<.10 and posq<=.25 and max(m['los'])<0 and len(m['obsvals'])>=13 and (1-posctx)>=.5
        tier='P1' if p1 else 'P2' if p2 else 'MIMICRY_SIGNAL' if mimic else 'P3' if observed[i]>0 else 'NO_DETECTABLE_REVERSAL'
        row={'compound_id':cid,'compound':name,'median_reversal_score':observed[i],'positive_query_fraction':posq,'random_background_percentile':percent[i],'empirical_P_upper':upper[i],'BH_FDR_upper':qu[i],'empirical_P_lower':lower[i],'BH_FDR_lower':ql[i],'LOQO_min':min(m['los']),'LOQO_max':max(m['los']),'context_positive_fraction':posctx,'evaluable_queries':len(m['obsvals']),'cross_query_IQR':iqr(m['obsvals']),'formal_tier':tier}
        primary_results.append(row);p_rows.append({k:row[k] for k in ['compound_id','compound','empirical_P_upper','BH_FDR_upper','empirical_P_lower','BH_FDR_lower','random_background_percentile']})
    write(WORK/"07_compound_level_primary_results.csv",primary_results);write(WORK/"09_random_compound_level_null_distribution.csv",comp_null);write(WORK/"10_empirical_p_and_BH_FDR.csv",p_rows);write(WORK/"11_candidate_tier_assignments.csv",[{'compound_id':r['compound_id'],'compound':r['compound'],'formal_tier':r['formal_tier']} for r in primary_results]);write(WORK/"12_leave_one_query_out.csv",loso_rows)
    note("Compound nulls, empirical P, BH-FDR and frozen tier assignments completed.")

    # Prespecified sensitivities that are executable from frozen inputs.
    lod=[]
    datasets=sorted({s['dataset'] for s in specs})
    for cid in comp_ids:
        for ds in datasets:
            vals=[cq_values[cid][s['qid']] for s in specs if s['dataset']!=ds]
            lod.append({'compound_id':cid,'omitted_dataset':ds,'remaining_query_count':len(vals),'median_reversal_score':float(np.median(vals)) if vals else 'NOT_EVALUABLE'})
    write(WORK/"13_leave_one_dataset_out.csv",lod)
    sens=[]
    # Cell and time strata, preserving query-equal hierarchy within each stratum.
    for dimension in ['cell','time']:
        levels=sorted({r[dimension] for r in context_real})
        for cid in comp_ids:
            for level in levels:
                qvals=[]
                for s in specs:
                    vals=[r['score'] for r in context_real if r['compound_id']==cid and r['query_id']==s['qid'] and r[dimension]==level]
                    if vals:qvals.append(float(np.median(vals)))
                if qvals:sens.append({'analysis':dimension.upper()+'_STRATA','compound_id':cid,'stratum':level,'evaluable_queries':len(qvals),'median_reversal_score':float(np.median(qvals)),'notes':'descriptive prespecified sensitivity'})
    # Dose low/high cutpoints frozen from metadata values before score use.
    dose_cut={cid:float(np.median(sorted({float(r['dose'].split()[0]) for r in meta if r['compound_id']==cid}))) for cid in comp_ids}
    for cid in comp_ids:
        for level in ['LOW','HIGH']:
            qvals=[]
            for s in specs:
                vals=[r['score'] for r in context_real if r['compound_id']==cid and r['query_id']==s['qid'] and ((float(r['dose'].split()[0])<=dose_cut[cid])==(level=='LOW'))]
                if vals:qvals.append(float(np.median(vals)))
            if qvals:sens.append({'analysis':'DOSE_STRATA','compound_id':cid,'stratum':level,'evaluable_queries':len(qvals),'median_reversal_score':float(np.median(qvals)),'notes':f"pre-score metadata median cutpoint={dose_cut[cid]} um"})
    # Landmark-only technical sensitivity for eligible queries.
    lm_status=np.array([r['landmark_status']=='LANDMARK' for r in genes])
    eligible_lm=[]
    for spec in specs:
        mask=lm_status[spec['idx']]; up=int(np.sum(spec['w'][mask]>0));down=int(np.sum(spec['w'][mask]<0))
        if up>=10 and down>=10:
            idx=spec['idx'][mask]; raw=spec['w'][mask]; pos=raw>0;neg=raw<0; w=np.r_[.5*np.abs(raw[pos])/np.abs(raw[pos]).sum(),-.5*np.abs(raw[neg])/np.abs(raw[neg]).sum()]; idx=np.r_[idx[pos],idx[neg]]
            s=score_profiles(Z,idx,w);cv,compv=aggregate_context(s,contexts,compound_contexts);eligible_lm.append(spec['qid'])
            for cid,v in compv.items():sens.append({'analysis':'LANDMARK_ONLY','compound_id':cid,'stratum':spec['qid'],'evaluable_queries':1,'median_reversal_score':v,'notes':'technical sensitivity; query met >=10 landmark genes per arm'})
    write(WORK/"14_prespecified_sensitivity_results.csv",sens)
    completion=[
        {'analysis':'PRIMARY_16','status':'COMPLETE','reason':''},{'analysis':'RANDOM_NULL','status':'COMPLETE','reason':''},{'analysis':'LEAVE_ONE_QUERY_OUT','status':'COMPLETE','reason':''},{'analysis':'LEAVE_ONE_DATASET_OUT','status':'COMPLETE','reason':''},{'analysis':'CELL_LINE_STRATA','status':'COMPLETE','reason':''},{'analysis':'DOSE_STRATA','status':'COMPLETE','reason':''},{'analysis':'TIME_STRATA','status':'COMPLETE','reason':''},{'analysis':'LANDMARK_ONLY_TECHNICAL','status':'COMPLETE_FOR_ELIGIBLE_QUERIES','reason':'eligible queries='+('|'.join(eligible_lm) if eligible_lm else 'NONE')},
        {'analysis':'ALL_19','status':'PRESPECIFIED_BUT_NOT_EXECUTABLE_INPUT_MISSING','reason':'no frozen matched random signatures for three secondary queries under amended 12,328-gene protocol'},
        {'analysis':'HIGH_QUALITY_LINCS_SUBSET','status':'PRESPECIFIED_BUT_NOT_EXECUTABLE_INPUT_MISSING','reason':'release-native quality field/cutoff absent'},
        {'analysis':'STEREOISOMER_SET','status':'PRESPECIFIED_BUT_NOT_EXECUTABLE_INPUT_MISSING','reason':'no frozen Level-5 execution index and matched random inputs for four mismatch compounds'},
    ]
    write(WORK/"20_prespecified_analysis_completion_matrix.csv",completion)
    write(WORK/"22_sensitivity_result_QA.csv",[
        {'analysis':r['analysis'],'status':r['status'],
         'qa_result':'PASS' if r['status'] in {'COMPLETE','COMPLETE_FOR_ELIGIBLE_QUERIES','PRESPECIFIED_BUT_NOT_EXECUTABLE_INPUT_MISSING'} else 'FAIL'}
        for r in completion
    ])
    qa=[
        {'check':'6 compounds','observed':len(primary_results),'expected':6,'status':'PASS' if len(primary_results)==6 else 'FAIL'},
        {'check':'16 primary queries used','observed':len(specs),'expected':16,'status':'PASS' if len(specs)==16 else 'FAIL'},
        {'check':'381 profiles traced','observed':len(meta),'expected':381,'status':'PASS' if len(meta)==381 else 'FAIL'},
        {'check':'341 contexts traced','observed':len(contexts),'expected':341,'status':'PASS' if len(contexts)==341 else 'FAIL'},
        {'check':'real profile rows','observed':len(profile_rows),'expected':381*16,'status':'PASS' if len(profile_rows)==381*16 else 'FAIL'},
        {'check':'random signatures scored','observed':sum(r['random_signatures'] for r in random_summary),'expected':16000,'status':'PASS' if sum(r['random_signatures'] for r in random_summary)==16000 else 'FAIL'},
        {'check':'compound null replicates','observed':len(comp_null),'expected':6000,'status':'PASS' if len(comp_null)==6000 else 'FAIL'},
        {'check':'no max/best context selection','observed':'median hierarchy','expected':'median hierarchy','status':'PASS'},
        {'check':'zero weights excluded','observed':'EIF1AY,HP audit-only','expected':'audit-only','status':'PASS'},
        {'check':'random master unchanged','observed':sha(RANDOM),'expected':EXPECTED_RANDOM,'status':'PASS' if sha(RANDOM)==EXPECTED_RANDOM else 'FAIL'},
        {'check':'GCTX unchanged','observed':sha(GCTX),'expected':EXPECTED_GCTX,'status':'PASS' if sha(GCTX)==EXPECTED_GCTX else 'FAIL'},
    ]
    write(WORK/"21_primary_result_QA.csv",qa)
    if any(r['status']!='PASS' for r in qa): raise RuntimeError("critical QA failure")
    limitations=["11,350/12,328 genes are L1000 model-inferred rather than independently directly measured.","Release-native quality subset was not executable because the frozen metadata lacked a quality field/cutoff.","All-19 and stereoisomer inferential sensitivities lacked amended matched-null inputs and were not improvised.","LINCS transcriptomic reversal is hypothesis-generating and requires independent transcriptomic/cellular validation."]
    final_status='PHASE3B_RESULTS_VALID_WITH_LIMITATIONS'
    report="# Phase 3B confirmatory screening report\n\n## Final status\n\n`"+final_status+"`\n\n"+"\n".join(f"- {r['compound']}: median={r['median_reversal_score']:.6g}; positive-query fraction={r['positive_query_fraction']:.3f}; empirical P={r['empirical_P_upper']:.6g}; BH-FDR={r['BH_FDR_upper']:.6g}; LOQO=[{r['LOQO_min']:.6g}, {r['LOQO_max']:.6g}]; context-positive fraction={r['context_positive_fraction']:.3f}; tier={r['formal_tier']}" for r in primary_results)+"\n\n## Boundaries\n\n"+"\n".join('- '+x for x in limitations)+"\n"
    (WORK/"23_phase3B_report.md").write_text(report,encoding='utf-8')
    (WORK/"24_interpretation_boundaries.md").write_text("# Interpretation boundaries\n\nPermitted: transcriptomic reversal candidate; perturbationally supported candidate; hypothesis-generating evidence.\n\nNot permitted: proven anti-skin-ageing efficacy, proven mTOR inhibition, proven autophagy activation, clinical efficacy, or completed experimental validation. The 12,328-gene space includes 978 directly measured and 11,350 model-inferred genes.\n",encoding='utf-8')
    # Publish only after every computation and QA has passed.
    for p in sorted(WORK.iterdir()): os.replace(p,OUT/p.name)
    WORK.rmdir(); note(f"Formal run completed successfully; status={final_status}")
    (OUT/"FORMAL_RUN_COMPLETED.txt").write_text(f"completion_time={now()}\nexit_code=0\nstatus={final_status}\nduration_seconds={time.time()-start:.3f}\n",encoding='utf-8')
    manifest_path=OUT/"25_freeze_manifest_sha256.csv"
    files=sorted(p for p in OUT.iterdir() if p.is_file() and p!=manifest_path)
    write(manifest_path,[{'file':p.name,'size_bytes':p.stat().st_size,'sha256':sha(p),'freeze_status':final_status} for p in files])
    print(final_status)

def main():
    a=argparse.ArgumentParser();a.add_argument('--toy-test',action='store_true');a.add_argument('--execute',action='store_true');args=a.parse_args()
    if args.toy_test:toy_tests();return
    if not args.execute:raise SystemExit("choose --toy-test or --execute")
    try:execute()
    except Exception:
        (OUT/"TECHNICAL_FAILURE_RESULTS_NOT_INTERPRETABLE.txt").write_text(f"time={now()}\nstatus=PHASE3B_EXECUTION_FAILED_OR_INVALID\n\n{traceback.format_exc()}",encoding='utf-8')
        raise
if __name__=='__main__':main()
