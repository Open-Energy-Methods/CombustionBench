"""Audit all integrated reaction-family vertices and D14 hierarchical shares."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.family_nested_attribution import *
from combustion_bench.common_state_ch3 import LEVELS
from scripts.aggregate_nested_radical_pools import inputs as d14_inputs
from scripts.aggregate_radical_pool_factorial import pinned as d12_pinned,unpack,sha,mechanism_identity

def inputs(dataset,registry,d12prior,d13prior,d14prior):
    reg=json.loads(registry.read_text());prov=json.loads((d14prior/"provenance.json").read_text())
    for k,v in dict(protocol=PROTOCOL,focus_children=list(FOCUS_CHILDREN),focus_metrics=list(METRICS),buckets=list(BUCKETS),endpoint_gate=ENDPOINT,grid_gate=GRID,closure_gate=CLOSURE,d14_run=50482729333).items():
        if reg[k]!=v:raise ValueError("D15 registry mismatch: "+k)
    priorreg=ROOT/"data/benchmarks/d14_nested_other_identity.json"
    for k,p in (("d14_archive_sha256",d14prior/"d14_aggregate_artifact.zip"),("d14_provenance_sha256",d14prior/"provenance.json"),("d14_registry_sha256",priorreg),("d14_solver_sha256",ROOT/"combustion_bench/nested_radical_pools.py")):
        if sha(p)!=reg[k]:raise ValueError("D14 identity mismatch: "+k)
    pr,p12,p13,source,cases,_,_=d14_inputs(dataset,priorreg,d12prior,d13prior)
    if (reg["donors"],reg["cases"],reg["reduced"])!=(pr["donors"],pr["cases"],pr["reduced"]):raise ValueError("Changed registered roster")
    pairs={f"{m}__{c}" for m in reg["donors"] for c in reg["cases"]}
    if set(prov["baseline_member_sha256"])!=pairs or prov["workflow_run"]!=reg["d14_run"] or not prov["independent_table_match"]:raise ValueError("Incomplete D14 provenance")
    with zipfile.ZipFile(d14prior/"d14_aggregate_artifact.zip") as f:
        summary=json.loads(f.read("summary.json"));status=pd.read_csv(io.BytesIO(f.read("status.csv")))
        shares=pd.read_csv(io.BytesIO(f.read("contributions.csv")),float_precision="round_trip")
        conditional=pd.read_csv(io.BytesIO(f.read("conditional.csv")),float_precision="round_trip")
    if summary!=dict(expected_pairs=20,passes=20,grid_failures=0,missing_or_inadmissible=0,baseline_mechanisms_unchanged=True) or len(status)!=20 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in reg["donors"] for c in reg["cases"]}:raise ValueError("D14 incomplete")
    if len(shares)!=10800 or len(conditional)!=34560 or not shares.accepted.all() or not conditional.accepted.all():raise ValueError("D14 reference roster")
    return reg,p12,p13,prov,source,cases,shares,conditional

def pinned(base,old,p12,p13,p14,source,label,cid):
    m12,h12=d12_pinned(base,p12,source,label,cid)
    h14=p14["baseline_member_sha256"][f"{label}__{cid}"]
    if {n:sha(old/n) for n in ("manifest.json","fine.npz","extra.npz")}!=h14:raise ValueError("D14 member identity mismatch")
    m14=json.loads((old/"manifest.json").read_text())
    if (m14["mechanism"],m14["case_id"],m14["status"],m14["protocol"],m14["d12_members"],m14["d13_members"])!=(label,cid,"pass","D14_nested_other_pool_v1",h12,p13["baseline_member_sha256"][f"{label}__{cid}"]):raise ValueError("D14 manifest mismatch")
    for new,k in zip(m14["mechanisms"],("donor_identity","reduced_identity"),strict=True):
        if new["mechanism"]!=m12[k]["mechanism"] or mechanism_identity(new)!=mechanism_identity(m12[k]):raise ValueError("D14 mechanism source mismatch")
    return m12,m14,h12,h14

def windows(z,case):
    obs=[o["z_m"] for o in case["observations"] if o["species"]=="CH3"]
    return ((z[0],z[-1]),(min(obs),max(obs)))

def audit(folder,base,old,case,m12,shares,conditional):
    rosters=[m12[k] for k in ("donor_reactions","reduced_reactions")]
    keys=sorted({r["signature"] for roster in rosters for r in roster})
    buckets=[bucket(k) for k in keys];presence=[{r["signature"] for r in roster} for roster in rosters]
    results={};numeric=[];summary=[];families=[];grouped=[]
    for level in LEVELS:
        d12=unpack(base/(level+".npz"));parent=unpack(old/(level+".npz"));raw=unpack(folder/(level+".npz"))
        z,T,common,a,b=projected_endpoints(d12,case);v=vertices(a,b,common)
        for k,w in (("z",z),("T",T),("common",common),("ar",v[:,common.index("AR")]),("radicals",RADICALS),("children",CHILDREN),("rate_kinds",RATES)):
            if not np.array_equal(parent[k],w):raise ValueError("D14 state identity mismatch: "+k)
        if not np.array_equal(d12["families"],keys) or not np.array_equal(raw["families"],keys) or not np.array_equal(raw["z"],z) or not np.array_equal(raw["scopes"],SCOPES):raise ValueError("D15 family/grid identity mismatch")
        if not np.array_equal(raw["windows"],np.array(windows(z,case))):raise ValueError("D15 window identity mismatch")
        out,diag=check(raw,parent,d12,windows(z,case),rosters,keys)
        numeric.append(dict(level=level,grid_points=len(z),evaluations=2*N*len(z),families=len(keys),**diag))
        for scope,r in zip(SCOPES,out,strict=True):results[level,scope]=r
    for scope in SCOPES:
        f,fc,fa,fp,fe,fs=results["fine",scope];e,ec,ea,ep,ee,es=results["extra",scope]
        scale=np.maximum(fs,es);grid=max(norm(f,e,scale),norm(fc,ec,scale),norm(fa,ea,scale),norm(fp,ep,scale));archive_error=0.
        for model,x,y,c,sc in zip(("donor","RMech2","symmetric_mean"),list(ea)+[ea.mean(axis=0)],list(ep)+[ep.mean(axis=0)],list(ec)+[ec.mean(axis=0)],list(es)+[es.max()],strict=True):
            # All six children and all four pair splits must match D14; independently
            # verify all 16 conditional Shapley contexts in the archived D14 aggregate.
            s=shares[(shares.scope==scope)&(shares.chemistry==model)].set_index(["child","metric","rate"])
            cs=conditional[(conditional.scope==scope)&(conditional.chemistry==model)].set_index(["radical_mask","child","rate"])
            if len(s)!=90 or not s.index.is_unique or len(cs)!=288 or not cs.index.is_unique:raise ValueError("D14 share reference identity")
            for j,child in enumerate(CHILDREN):
                for ri,rate in enumerate(RATES):
                    for metric,v in zip(("nested_other",)+tuple(r+"+other" for r in RADICALS),[x[j,ri]]+[y[k,j,ri] for k in range(len(RADICALS))],strict=True):
                        archive_error=max(archive_error,abs(float(v.sum())-float(s.loc[(child,metric,rate),"value_kmol_m2_s"]))/sc)
                    for rm in range(NR):
                        archive_error=max(archive_error,abs(float(c[rm,j,ri].sum())-float(cs.loc[(rm,child,rate),"value_kmol_m2_s"]))/sc)
            for child in FOCUS_CHILDREN:
                j=CHILDREN.index(child)
                for metric,v in zip(METRICS,(x[j],y[0,j],y[2,j]),strict=True):
                    for k,key in enumerate(keys):
                        families.append(dict(scope=scope,chemistry=model,child=child,metric=metric,signature=key,bucket=buckets[k],donor_present=key in presence[0],reduced_present=key in presence[1],**{r:float(v[ri,k]) for ri,r in enumerate(RATES)}))
                    for group in BUCKETS:
                        ids=[k for k,b in enumerate(buckets) if b==group]
                        grouped.append(dict(scope=scope,chemistry=model,child=child,metric=metric,bucket=group,**{r:float(v[ri,ids].sum()) for ri,r in enumerate(RATES)}))
        if archive_error>ENDPOINT:raise ValueError("D14 archive share replay gate")
        summary.append(dict(scope=scope,grid_change=grid,grid_pass=grid<=GRID,closure=max(fe,ee),archive_replay=float(archive_error),family_count=len(keys)))
    return dict(summary=summary,numerical=numeric,families=families,buckets=grouped)

def run(dataset,registry,d12prior,d13prior,d14prior,d12raw,d14raw,isolated,output):
    reg,p12,p13,p14,source,cases,shares,conditional=inputs(dataset,registry,d12prior,d13prior,d14prior)
    status=[];allrows={k:[] for k in ("summary","numerical","families","buckets")}
    for label in reg["donors"]:
        for cid in reg["cases"]:
            ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d12raw/slot;old=d14raw/slot
            try:
                m12,m14,h12,h14=pinned(base,old,p12,p13,p14,source,label,cid)
                m=json.loads((folder/"manifest.json").read_text())
                expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d12_members=h12,d14_members=h14,solver_sha256=sha(ROOT/"combustion_bench/family_nested_attribution.py"),registry_sha256=sha(registry),cantera=m14["cantera"])
                if any(m.get(k)!=v for k,v in expected.items()):raise ValueError("D15 manifest mismatch")
                for new,prev in zip(m["mechanisms"],m14["mechanisms"],strict=True):
                    if new["mechanism"]!=prev["mechanism"] or mechanism_identity(new)!=mechanism_identity(prev) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("D15 mechanism mismatch")
                if m["rosters"]!=[m12[k] for k in ("donor_reactions","reduced_reactions")]:raise ValueError("D15 reaction roster mismatch")
                rows=audit(folder,base,old,cases[cid],m12,shares[(shares.mechanism==label)&(shares.case_id==cid)],conditional[(conditional.mechanism==label)&(conditional.case_id==cid)])
                wanted="pass" if all(r["grid_pass"] for r in rows["summary"]) else "grid_failed"
                if m["status"]!=wanted:raise ValueError("D15 numerical status mismatch")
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
    for n in ("dataset","registry","d12prior","d13prior","d14prior","d12raw","d14raw","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
