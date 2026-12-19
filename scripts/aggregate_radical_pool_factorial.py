"""Recompute all D13 metrics from pinned D12 states and raw D13 local rates."""
import argparse,hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.radical_pool_factorial import (PROTOCOL,GROUPS,TARGETS,RATES,BALANCE,N,ENDPOINT,GRID,CLOSURE,projected_endpoints,vertices,check_rates,factorize,integrated)
from combustion_bench.burner_profiles import load_dataset
from combustion_bench.common_state_ch3 import LEVELS,SCOPES
from scripts.aggregate_burner_multimechanism_continuation import mechanism_identity,source_identity

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def unpack(path):
    with np.load(path,allow_pickle=False) as f:return {k:f[k] for k in f.files}

def inputs(dataset,registry,prior):
    reg=json.loads(registry.read_text());prov=json.loads((prior/"provenance.json").read_text())
    for k,v in dict(protocol=PROTOCOL,groups=list(GROUPS),balance=BALANCE,endpoint_gate=ENDPOINT,grid_gate=GRID,closure_gate=CLOSURE,reduced="RMech2",d12_run=50409021310).items():
        if reg[k]!=v:raise ValueError("D13 registration mismatch: "+k)
    for k,p in (("d12_archive_sha256",prior/"d12_aggregate_artifact.zip"),("d12_provenance_sha256",prior/"provenance.json"),("d12_registry_sha256",ROOT/"data/benchmarks/d12_common_state_identity.json"),("d12_solver_sha256",ROOT/"combustion_bench/common_state_ch3.py")):
        if sha(p)!=reg[k]:raise ValueError("D12 identity mismatch: "+k)
    old=json.loads((ROOT/"data/benchmarks/d12_common_state_identity.json").read_text())
    if (reg["donors"],reg["cases"])!=(old["donors"],old["cases"]):raise ValueError("Changed registered roster")
    pairs={f"{m}__{c}" for m in reg["donors"] for c in reg["cases"]}
    if len(pairs)!=20 or set(prov["baseline_member_sha256"])!=pairs or prov["workflow_run"]!=reg["d12_run"] or not prov["independent_table_match"]:raise ValueError("D12 provenance incomplete")
    with zipfile.ZipFile(prior/"d12_aggregate_artifact.zip") as f:
        summary=json.loads(f.read("summary.json"));status=pd.read_csv(io.BytesIO(f.read("status.csv")));results=pd.read_csv(io.BytesIO(f.read("summary.csv")))
    if summary!=dict(expected_pairs=20,passes=20,grid_failures=0,missing_or_inadmissible=0,baseline_mechanisms_unchanged=True) or len(status)!=20 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in reg["donors"] for c in reg["cases"]}:raise ValueError("D12 scientific evidence incomplete")
    if len(results)!=40 or set(zip(results.mechanism,results.case_id,results.scope))!={(m,c,s) for m in reg["donors"] for c in reg["cases"] for s in SCOPES} or not results.accepted.all():raise ValueError("D12 summary roster mismatch")
    source,cases=load_dataset(dataset)
    return reg,prov,source,{c["case_id"]:c for c in cases},results

def pinned(folder,prov,source,label,cid):
    members=prov["baseline_member_sha256"][f"{label}__{cid}"]
    if {n:sha(folder/n) for n in ("manifest.json","fine.npz","extra.npz")}!=members:raise ValueError("D12 raw member identity mismatch")
    m=json.loads((folder/"manifest.json").read_text())
    if (m["mechanism"],m["case_id"],m["status"],m["reduced"])!=(label,cid,"pass","RMech2") or any(source_identity(m[k]["source"])!=source_identity(source) for k in ("donor_identity","reduced_identity")):raise ValueError("D12 raw manifest or source identity mismatch")
    return m,members

def evaluate_audit(folder,base,case,reference):
    result={};numeric=[];masks=[];shap=[];inter=[];sumrows=[]
    for level in LEVELS:
        raw=unpack(base/(level+".npz"));d=unpack(folder/(level+".npz"))
        z,T,common,a,b=projected_endpoints(raw,case);v=vertices(a,b,common)
        if not np.array_equal(d["z"],z) or not np.array_equal(d["common"],common) or not np.array_equal(d["T"],T) or not np.array_equal(d["groups"],GROUPS) or not np.array_equal(d["targets"],TARGETS) or not np.array_equal(d["rate_kinds"],RATES):raise ValueError("D13 grid, species or factor identity mismatch")
        if not np.array_equal(d["ar"],v[:,common.index(BALANCE),:]):raise ValueError("Hybrid AR identity mismatch")
        r=d["rates"];diag=check_rates(r,raw,d["element"],d["gross_closure"])
        numeric.append(dict(level=level,grid_points=len(z),min_hybrid_ar=float(v[:,common.index(BALANCE)].min()),max_ar_displacement=float(np.max(abs(v[:,common.index(BALANCE)]-a[common.index(BALANCE)]))),max_sum_error=float(np.max(abs(v.sum(axis=1)-1))),**diag))
        obs=[o["z_m"] for o in case["observations"] if o["species"]=="CH3"]
        for scope,lo,hi in ((SCOPES[0],z[0],z[-1]),(SCOPES[1],min(obs),max(obs))):
            i=integrated(z,r,lo,hi);contr,sh,err=factorize(i)
            result[level,scope]=(i,contr,sh,err)
    for scope in SCOPES:
        f,fd,fs,fe=result["fine",scope];e,ed,es,ee=result["extra",scope]
        # All integrated raw vertices and attribution terms; scale by the
        # maximum integrated gross source for each chemistry/target.
        scale=np.maximum(np.max(np.maximum(f[:,:,:2],e[:,:,:2]),axis=(1,2)),1e-30)
        grid=float(max(np.max(abs(f-e)/scale[:,None,None,:]),np.max(abs(fd-ed)/scale[:,None,None,:]),np.max(abs(fs-es)/scale[:,None,None,:])))
        old=reference[reference.scope==scope].iloc[0]
        ch3=TARGETS.index("CH3");state=float((e[:,-1,2,ch3]-e[:,0,2,ch3]).mean())
        state_replay=abs(state-float(old.state))/max(float(old.native_scale),1e-30)
        if state_replay>ENDPOINT:raise ValueError("Archived D12 integrated CH3 state replay gate")
        sumrows.append(dict(scope=scope,grid_change=grid,grid_pass=grid<=GRID,shapley_closure=max(fe,ee),d12_state_kmol_m2_s=float(old.state),d13_state_kmol_m2_s=state,d12_state_replay=state_replay,**{g:float(es[:,j,2,ch3].mean()) for j,g in enumerate(GROUPS)},**{f"interaction_order_{k}":float(sum(ed[:,m,2,ch3].mean() for m in range(1,N) if m.bit_count()==k)) for k in range(1,len(GROUPS)+1)}))
        for model,x,y,q in zip(("donor","RMech2","symmetric_mean"),list(e)+[e.mean(axis=0)],list(ed)+[ed.mean(axis=0)],list(es)+[es.mean(axis=0)],strict=True):
            for rate,ri in zip(RATES,range(3)):
                for t,ti in zip(TARGETS,range(len(TARGETS))):
                    for mask in range(N):
                        masks.append(dict(scope=scope,chemistry=model,rate=rate,target=t,mask=mask,integral_kmol_m2_s=float(x[mask,ri,ti])))
                        if mask:inter.append(dict(scope=scope,chemistry=model,rate=rate,target=t,mask=mask,groups="+".join(g for j,g in enumerate(GROUPS) if mask&(1<<j)),order=mask.bit_count(),contrast_kmol_m2_s=float(y[mask,ri,ti])))
                    for j,g in enumerate(GROUPS):
                        shap.append(dict(scope=scope,chemistry=model,rate=rate,target=t,group=g,contribution_kmol_m2_s=float(q[j,ri,ti])))
    return dict(summary=sumrows,numerical=numeric,vertices=masks,shapley=shap,interactions=inter)

def run(dataset,registry,prior,d12raw,isolated,output):
    reg,prov,source,cases,refs=inputs(dataset,registry,prior)
    status=[];allrows={k:[] for k in ("summary","numerical","vertices","shapley","interactions")}
    for label in reg["donors"]:
        for cid in reg["cases"]:
            ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d12raw/slot
            try:
                old,members=pinned(base,prov,source,label,cid)
                m=json.loads((folder/"manifest.json").read_text())
                expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d12_members=members,solver_sha256=sha(ROOT/"combustion_bench/radical_pool_factorial.py"),registry_sha256=sha(registry),cantera=old["donor_identity"]["cantera"])
                if any(m.get(k)!=v for k,v in expected.items()):raise ValueError("D13 manifest identity mismatch")
                for new,k in zip(m["mechanisms"],("donor_identity","reduced_identity"),strict=True):
                    if new["mechanism"]!=old[k]["mechanism"] or mechanism_identity(new)!=mechanism_identity(old[k]) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("D13 mechanism source identity mismatch")
                rows=evaluate_audit(folder,base,cases[cid],refs[(refs.mechanism==label)&(refs.case_id==cid)])
                wanted="pass" if all(r["grid_pass"] for r in rows["summary"]) else "grid_failed"
                if m["status"]!=wanted:raise ValueError("D13 numerical status mismatch")
                for k,r in rows.items():
                    reported=pd.read_csv(folder/(k+".csv"),keep_default_na=False)
                    pd.testing.assert_frame_equal(reported,pd.DataFrame(r),check_exact=False,rtol=1e-10,atol=1e-15,check_dtype=False)
                    allrows[k].extend(dict(**ident,accepted=wanted=="pass",**x) for x in r)
                status.append(dict(**ident,status=wanted))
            except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
                status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,r in dict(status=status,**allrows).items():pd.DataFrame(r).to_csv(output/(k+".csv"),index=False)
    summary=dict(expected_pairs=20,passes=sum(x["status"]=="pass" for x in status),grid_failures=sum(x["status"]=="grid_failed" for x in status),missing_or_inadmissible=sum(x["status"]=="missing_or_inadmissible" for x in status),baseline_mechanisms_unchanged=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","registry","prior","d12raw","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    args=p.parse_args();run(**vars(args))
