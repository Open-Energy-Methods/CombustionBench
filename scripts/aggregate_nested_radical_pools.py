"""Recompute D14 attributions from full raw local CH3 rates and pinned D12/D13."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.nested_radical_pools import *
from combustion_bench.common_state_ch3 import LEVELS,SCOPES
from scripts.aggregate_radical_pool_factorial import inputs as d13_inputs,pinned as d12_pinned,unpack,sha,mechanism_identity

def inputs(dataset,registry,d12prior,d13prior):
    reg=json.loads(registry.read_text());prov=json.loads((d13prior/"provenance.json").read_text())
    for k,v in dict(protocol=PROTOCOL,children=list(CHILDREN),radicals=list(RADICALS),balance=BALANCE,parent_masks=list(PARENT_MASKS),endpoint_gate=ENDPOINT,grid_gate=GRID,closure_gate=CLOSURE,d13_run=50480954016).items():
        if reg[k]!=v:raise ValueError("D14 registered design mismatch: "+k)
    priorreg=ROOT/"data/benchmarks/d13_radical_pool_identity.json"
    for k,p in (("d13_archive_sha256",d13prior/"d13_aggregate_artifact.zip"),("d13_provenance_sha256",d13prior/"provenance.json"),("d13_registry_sha256",priorreg),("d13_solver_sha256",ROOT/"combustion_bench/radical_pool_factorial.py")):
        if sha(p)!=reg[k]:raise ValueError("D13 identity mismatch: "+k)
    pr,p12,source,cases,_=d13_inputs(dataset,priorreg,d12prior)
    if (reg["donors"],reg["cases"],reg["reduced"])!=(pr["donors"],pr["cases"],pr["reduced"]):raise ValueError("Changed registered roster")
    pairs={f"{m}__{c}" for m in reg["donors"] for c in reg["cases"]}
    if set(prov["baseline_member_sha256"])!=pairs or prov["workflow_run"]!=reg["d13_run"] or not prov["independent_table_match"]:raise ValueError("Incomplete D13 provenance")
    with zipfile.ZipFile(d13prior/"d13_aggregate_artifact.zip") as f:
        summary=json.loads(f.read("summary.json"));status=pd.read_csv(io.BytesIO(f.read("status.csv")))
        phi=pd.read_csv(io.BytesIO(f.read("shapley.csv")),float_precision="round_trip")
        interactions=pd.read_csv(io.BytesIO(f.read("interactions.csv")),float_precision="round_trip")
    if summary!=dict(expected_pairs=20,passes=20,grid_failures=0,missing_or_inadmissible=0,baseline_mechanisms_unchanged=True) or len(status)!=20 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in reg["donors"] for c in reg["cases"]}:raise ValueError("D13 incomplete")
    phi=phi[(phi.target=="CH3")&(phi.group=="other")]
    interactions=interactions[(interactions.target=="CH3")&interactions.groups.isin([r+"+other" for r in RADICALS])]
    if len(phi)!=20*2*3*3 or len(interactions)!=20*2*3*3*4 or not phi.accepted.all() or not interactions.accepted.all():raise ValueError("D13 parent reference roster")
    return reg,p12,prov,source,cases,phi,interactions

def pinned(base,old,p12,p13,source,label,cid):
    m12,h12=d12_pinned(base,p12,source,label,cid)
    h13=p13["baseline_member_sha256"][f"{label}__{cid}"]
    if {n:sha(old/n) for n in ("manifest.json","fine.npz","extra.npz")}!=h13:raise ValueError("D13 raw member identity mismatch")
    m13=json.loads((old/"manifest.json").read_text())
    if (m13["mechanism"],m13["case_id"],m13["status"],m13["protocol"],m13["d12_members"])!=(label,cid,"pass","D13_radical_pool_factorial_v1",h12):raise ValueError("D13 raw manifest mismatch")
    return m12,m13,h12,h13

def audit(folder,base,old,case,reference_phi,reference_pairs):
    result={};numeric=[];summ=[];contributions=[];conditional=[]
    for level in LEVELS:
        raw=unpack(base/(level+".npz"));parent=unpack(old/(level+".npz"));d=unpack(folder/(level+".npz"))
        z,T,common,a,b=projected_endpoints(raw,case);v=vertices(a,b,common)
        for k,w in (("z",z),("T",T),("common",common),("radicals",RADICALS),("children",CHILDREN),("rate_kinds",RATES),("ar",v[:,common.index(BALANCE),:])):
            if not np.array_equal(d[k],w):raise ValueError("D14 state mismatch: "+k)
        if not np.array_equal(parent["z"],z) or not np.array_equal(parent["common"],common) or not np.array_equal(parent["T"],T) or not np.array_equal(parent["groups"],PARENT_GROUPS):raise ValueError("D13 state mismatch")
        r=d["rates"];diag=check_rates(r,parent,d["element"],d["gross_closure"],z)
        numeric.append(dict(level=level,grid_points=len(z),evaluations=2*N*len(z),min_hybrid_ar=float(v[:,common.index(BALANCE)].min()),max_ar_displacement=float(np.max(abs(v[:,common.index(BALANCE)]-a[common.index(BALANCE)]))),max_sum_error=float(np.max(abs(v.sum(axis=1)-1))),**diag))
        obs=[o["z_m"] for o in case["observations"] if o["species"]=="CH3"]
        for scope,lo,hi in ((SCOPES[0],z[0],z[-1]),(SCOPES[1],min(obs),max(obs))):
            i=integrated(z,r,lo,hi);result[level,scope]=(i,*attributions(i))
    for scope in SCOPES:
        f,fc,fa,fp,_,fe=result["fine",scope];e,ec,ea,ep,phi,ee=result["extra",scope]
        scale=np.maximum(np.max(np.maximum(f[:,:,:2],e[:,:,:2]),axis=(1,2)),1e-30)
        def norm(a,b):return float(np.max(abs(a-b)/scale.reshape((2,)+(1,)*(a.ndim-1))))
        grid=max(norm(f,e),norm(fc,ec),norm(fa,ea),norm(fp,ep))
        archive_error=0.
        for model,x,y,c,g in zip(("donor","RMech2","symmetric_mean"),list(ea)+[ea.mean(axis=0)],list(ep)+[ep.mean(axis=0)],list(ec)+[ec.mean(axis=0)],list(phi)+[phi.mean(axis=0)],strict=True):
            for ri,rate in enumerate(RATES):
                p=reference_phi[(reference_phi.scope==scope)&(reference_phi.chemistry==model)&(reference_phi.rate==rate)]
                if len(p)!=1:raise ValueError("D13 phi identity")
                old_phi=float(p.contribution_kmol_m2_s.iloc[0]);archive_error=max(archive_error,abs(x[:,ri].sum()-old_phi)/scale.max())
                for j,rad in enumerate(RADICALS):
                    p=reference_pairs[(reference_pairs.scope==scope)&(reference_pairs.chemistry==model)&(reference_pairs.rate==rate)&(reference_pairs.groups==rad+"+other")]
                    if len(p)!=1:raise ValueError("D13 interaction identity")
                    archive_error=max(archive_error,abs(y[j,:,ri].sum()-float(p.contrast_kmol_m2_s.iloc[0]))/scale.max())
                for j,child in enumerate(CHILDREN):
                    contributions.append(dict(scope=scope,chemistry=model,rate=rate,child=child,metric="nested_other",value_kmol_m2_s=float(x[j,ri])))
                    for k,rad in enumerate(RADICALS):contributions.append(dict(scope=scope,chemistry=model,rate=rate,child=child,metric=rad+"+other",value_kmol_m2_s=float(y[k,j,ri])))
                    for radmask in range(NR):conditional.append(dict(scope=scope,chemistry=model,rate=rate,radical_mask=radmask,child=child,value_kmol_m2_s=float(c[radmask,j,ri])))
        if archive_error>ENDPOINT:raise ValueError("D13 aggregate attribution replay gate")
        # Convenient summary: symmetric net source only.
        values=ea.mean(axis=0)[:,2];pairs=ep.mean(axis=0)[:,:,2]
        row=dict(scope=scope,grid_change=grid,grid_pass=grid<=GRID,closure=max(fe,ee),archive_replay=archive_error,other_total=float(values.sum()))
        for j,child in enumerate(CHILDREN):
            row[child]=float(values[j]);row["H_x_"+child]=float(pairs[0,j]);row["OH_x_"+child]=float(pairs[2,j])
        row.update(H_other_total=float(pairs[0].sum()),OH_other_total=float(pairs[2].sum()))
        summ.append(row)
    return dict(summary=summ,numerical=numeric,contributions=contributions,conditional=conditional)

def run(dataset,registry,d12prior,d13prior,d12raw,d13raw,isolated,output):
    reg,p12,p13,source,cases,phi,inter=inputs(dataset,registry,d12prior,d13prior)
    status=[];allrows={k:[] for k in ("summary","numerical","contributions","conditional")}
    for label in reg["donors"]:
        for cid in reg["cases"]:
            ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d12raw/slot;old=d13raw/slot
            try:
                m12,m13,h12,h13=pinned(base,old,p12,p13,source,label,cid)
                m=json.loads((folder/"manifest.json").read_text())
                expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d12_members=h12,d13_members=h13,solver_sha256=sha(ROOT/"combustion_bench/nested_radical_pools.py"),registry_sha256=sha(registry),cantera=m13["cantera"])
                if any(m.get(k)!=v for k,v in expected.items()):raise ValueError("D14 manifest mismatch")
                for new,prev in zip(m["mechanisms"],m13["mechanisms"],strict=True):
                    if new["mechanism"]!=prev["mechanism"] or mechanism_identity(new)!=mechanism_identity(prev) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("D14 mechanism identity mismatch")
                rows=audit(folder,base,old,cases[cid],phi[(phi.mechanism==label)&(phi.case_id==cid)],inter[(inter.mechanism==label)&(inter.case_id==cid)])
                wanted="pass" if all(r["grid_pass"] for r in rows["summary"]) else "grid_failed"
                if m["status"]!=wanted:raise ValueError("D14 numerical status mismatch")
                for k,r in rows.items():
                    reported=pd.read_csv(folder/(k+".csv"),float_precision="round_trip",keep_default_na=False)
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
    for n in ("dataset","registry","d12prior","d13prior","d12raw","d13raw","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
