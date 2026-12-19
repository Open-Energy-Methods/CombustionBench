"""D19 independent raw reconstruction of finite donor removal and RMech2 contrasts."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.methyl_pair_removal import *
from combustion_bench.methyl_sink_response import validate_state as old_validate
from scripts.aggregate_abstraction_response import predict
from scripts.aggregate_radical_pool_factorial import sha,unpack,mechanism_identity,source_identity
from combustion_bench.burner_profiles import load_dataset

TABLES=("numerical","profiles","ch3_vertices","ch3_points","interactions","family_budgets","fixed_native","controls","comparator")
def inputs(dataset,registry,prior,d7archive):
    reg=json.loads(registry.read_text());old=json.loads((ROOT/"data/benchmarks/d18_methyl_sink_identity.json").read_text())
    d16=json.loads((ROOT/"data/benchmarks/d16_abstraction_response_identity.json").read_text())
    for k,v in dict(protocol=PROTOCOL,donors=[m for m in old["mechanisms"] if m!="RMech2"],reduced="RMech2",cases=old["cases"],target_families=list(TARGETS),multipliers=list(FACTORS),new_plan=[list((stage,list(v),start)) for stage,v,start in new_plan()],grid_gate=GRID,rate_grid_gate=RATE_GRID,control_gate=REPLAY,source_closure_gate=RATE_CLOSURE_LIMIT,d18_run=50543976513).items():
        if reg[k]!=v:raise ValueError("D19 registration mismatch: "+k)
    for k,p in (("d18_archive",prior/"d18_aggregate_artifact.zip"),("d18_provenance",prior/"provenance.json"),("d18_registry",ROOT/"data/benchmarks/d18_methyl_sink_identity.json"),("d18_solver",ROOT/"combustion_bench/methyl_sink_response.py"),("d7_archive",d7archive)):
        if sha(p)!=reg[k+"_sha256"]:raise ValueError("Prior identity mismatch: "+k)
    prov=json.loads((prior/"provenance.json").read_text())
    pairs={f"{m}__{c}" for m in old["mechanisms"] for c in reg["cases"]}
    if set(reg["baseline_members"])!=pairs or set(prov["artifacts"])!=pairs or prov["workflow_run"]!=reg["d18_run"] or not prov["independent_table_match"]:raise ValueError("D18 provenance incomplete")
    for slot in pairs:
        m=slot.split("__")[0];names={"manifest.json"}|{f"{g}__{s}.npz" for g in LEVELS for s in (INHERITED.values() if m in reg["donors"] else ["baseline"])}
        if set(reg["baseline_members"][slot])!=names or any(reg["baseline_members"][slot][n]!=h for n,h in prov["raw_member_sha256"][slot].items() if n in names):raise ValueError("D18 member pin mismatch")
    with zipfile.ZipFile(prior/"d18_aggregate_artifact.zip") as z:
        summary=json.loads(z.read("summary.json"));status=pd.read_csv(io.BytesIO(z.read("status.csv")));profiles=pd.read_csv(io.BytesIO(z.read("profiles.csv")),float_precision="round_trip")
    if summary["passes"]!=25 or summary["missing_or_inadmissible"] or summary["numerical_gate_failures"] or len(status)!=25 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in old["mechanisms"] for c in reg["cases"]}:raise ValueError("D18 incomplete")
    with zipfile.ZipFile(d7archive) as z:points=pd.read_csv(io.BytesIO(z.read("matched_points.csv")),keep_default_na=False,float_precision="round_trip")
    source,cases=load_dataset(dataset)
    if source_identity(source)!=d16["source"]:raise ValueError("Source identity mismatch")
    return reg,old,{c["case_id"]:c for c in cases},points,profiles

def pinned(base,reg,old,label,cid):
    members=reg["baseline_members"][f"{label}__{cid}"]
    if {n:sha(base/n) for n in members}!=members:raise ValueError("D18 raw member mismatch")
    m=json.loads((base/"manifest.json").read_text());by=partition(m["roster"])
    if (m["protocol"],m["mechanism"],m["case_id"],m["status"],m["solver_sha256"],m["registry_sha256"])!=("D18_native_methyl_consumption_response_v1",label,cid,"pass",reg["d18_solver_sha256"],reg["d18_registry_sha256"]) or m["partition"]!=by or old["targets"][label]!=by:raise ValueError("D18 manifest mismatch")
    if label==reg["reduced"] and any(by[k] for k in TARGETS):raise ValueError("Reduced control unexpectedly contains two-methyl target")
    if label in reg["donors"] and not all(by[k] for k in TARGETS):raise ValueError("Donor target missing")
    return m,members

def inherited(base,g,case,m):
    b=unpack(base/f"{g}__baseline.npz");aa={}
    for v,s in INHERITED.items():
        raw=unpack(base/f"{g}__{s}.npz");old_validate(raw,b,case,m["roster"],m["n_reactions"],s)
        np.testing.assert_array_equal(raw["multipliers"],vector(m["n_reactions"],partition(m["roster"]),v));aa[v]=raw
    return aa

def comparison(comp,g,case,cm):
    b=unpack(comp/f"{g}__baseline.npz");old_validate(b,b,case,cm["roster"],cm["n_reactions"],"baseline")
    return b

def manifest_check(m,prev,cm,registry,members,cmembers,label,cid):
    expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d18_members=members,rmech2_members=cmembers,solver_sha256=sha(ROOT/"combustion_bench/methyl_pair_removal.py"),registry_sha256=sha(registry),cantera=prev["cantera"],roster=prev["roster"],n_reactions=prev["n_reactions"])
    if any(m.get(k)!=v for k,v in expected.items()) or cm["cantera"]!=prev["cantera"]:raise ValueError("D19 manifest identity mismatch")
    new=m["identity"];old=prev["identity"]
    if new["mechanism"]!=label or mechanism_identity(new)!=mechanism_identity(old) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Native mechanism changed")

def audit(folder,base,comp,case,m,prev,cm,reference,comp_ref,prior,comp_prior):
    rows=m["roster"];by=partition(rows);ix={k:[i for i,q in enumerate(rows) if q["reaction_index"] in ids] for k,ids in by.items()}
    out={k:[] for k in TABLES};state={};ctrl={};r2={}
    for g in LEVELS:
        aa=inherited(base,g,case,prev);orig=aa[BASE]
        r2[g]=comparison(comp,g,case,cm)
        for v,raw in aa.items():state[g,v]=raw
        for stage,v,start in new_plan():
            raw=unpack(folder/f"{g}__{stage}.npz");diag=validate(raw,orig,case,rows,m["n_reactions"],v,start)
            if stage==key(v):state[g,v]=raw
            else:ctrl[g,stage]=raw
            out["numerical"].append(dict(grid=g,stage=stage,start=start,a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],grid_points=len(raw["z"]),**diag))
    if len(state["extra",BASE]["z"])<=len(state["fine",BASE]["z"]):raise ValueError("Grid ladder invalid")
    c3=reference[reference.species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    # Full CH3 directionally signed budgets, plus exact zeros for absent/disabled reactions.
    max_control_rate=0.
    for scope,l,h in (("original_domain",case["z_m"][0],case["z_m"][-1]),("measured_CH3_window",lo,hi)):
        arr={k:budget_array(raw,rows,l,h) for k,raw in state.items()}
        base_b=arr["extra",BASE];gross=max(float(base_b[:,3].sum()),1e-30);base_net=float(base_b[:,2].sum())
        for v in CUBE:
            f,e=[arr[g,v] for g in LEVELS]
            for k,inds in list(ix.items())+[("all_CH3",list(range(len(rows))))]:
                if not inds:continue
                q,t=f[inds].sum(axis=0),e[inds].sum(axis=0);grid=float(np.max(abs(q[:3]-t[:3]))/max(q[3],t[3],1e-30))
                required=k in TARGETS or k=="all_CH3"
                out["family_budgets"].append(dict(scope=scope,vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],family=k,production=t[0],destruction=t[1],net=t[2],absolute_activity=t[3],grid_change=grid,grid_gate_required=required,grid_pass=grid<=RATE_GRID))
            frozen=base_net+sum((FACTORS[i]-1.)*float(base_b[ix[k],2].sum()) for i,k in zip(v,TARGETS,strict=True));actual=float(e[:,2].sum())
            out["fixed_native"].append(dict(scope=scope,vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],base_net=base_net,fixed_state_net=frozen,native_net=actual,baseline_absolute_activity=gross,fixed_delta_over_gross=(frozen-base_net)/gross,native_delta_over_gross=(actual-base_net)/gross,relaxation_delta_over_gross=(actual-frozen)/gross))
        for g in LEVELS:
            for stage,v,start in control_plan():
                a=arr[g,v];b=budget_array(ctrl[g,stage],rows,l,h)
                for k,inds in [(j,ix[j]) for j in TARGETS]+[("all_CH3",list(range(len(rows))))]:
                    t,u=a[inds].sum(axis=0),b[inds].sum(axis=0)
                    error=float(np.max(abs(t[:3]-u[:3]))/max(t[3],u[3],1e-30))
                    max_control_rate=max(max_control_rate,error)
                    out["controls"].append(dict(grid=g,stage=stage,vertex=key(v),metric="budget_"+scope+"_"+k,error=error,pass_gate=error<=REPLAY))
    names=state["extra",BASE]["species"].tolist()
    max_native=0.;j=names.index("CH3")
    for g in LEVELS:
        for stage,v,start in control_plan():
            error=relative_profile_change(state[g,v]["X"][j],ctrl[g,stage]["X"][j]);max_native=max(max_native,error)
            out["controls"].append(dict(grid=g,stage=stage,vertex=key(v),metric="native_CH3",error=error,pass_gate=error<=REPLAY))
    max_replay=0.
    for name in sorted(set(reference.species)):
        r=reference[reference.species==name].sort_values("source_locator")
        if name not in names:
            if set(r.status)!={"unsupported_species"}:raise ValueError("Species support changed")
            continue
        if set(r.status)!={"pass"} or r.source_locator.duplicated().any():raise ValueError("Source cells invalid")
        z=r.z_m.astype(float).to_numpy();measured=r.measured_X.astype(float).to_numpy();orig=r.predicted_X.astype(float).to_numpy()
        vals={k:predict(raw,name,z) for k,raw in state.items()};b=vals["extra",BASE];scale=max(float(np.max(abs(b))),1e-8)
        if relative_profile_change(orig,b)>REPLAY:raise ValueError("D7/D9 source replay")
        p=prior[prior.species==name].set_index("stage");replay=0.
        for v,stage in INHERITED.items():
            current=profile_metrics(measured,b,vals["extra",v])
            replay=max(replay,max(abs(current[k]-float(p.loc[stage,k]))/(1. if k=="nrmse" else scale) for k in ("nrmse","predicted_peak_X","bias_X")))
        max_replay=max(max_replay,replay)
        if replay>REPLAY:raise ValueError("D18 axis metric replay")
        noise=0.
        for g in LEVELS:
            for stage,v,start in control_plan():
                e=relative_profile_change(vals[g,v],predict(ctrl[g,stage],name,z))
                noise=max(noise,float(np.max(abs(vals[g,v]-predict(ctrl[g,stage],name,z)))/scale))
                out["controls"].append(dict(grid=g,stage=stage,vertex=key(v),metric="sampled_"+name,error=e,pass_gate=e<=REPLAY))
        other=None
        if name=="CH3":
            rr=comp_ref[comp_ref.species==name].sort_values("source_locator")
            if list(rr.source_locator)!=list(r.source_locator) or set(rr.status)!={"pass"} or not np.array_equal(rr.z_m.astype(float),z) or not np.array_equal(rr.measured_X.astype(float),measured):raise ValueError("RMech2 matched cell mismatch")
            other=predict(r2["extra"],name,z);pf=predict(r2["fine"],name,z)
            if relative_profile_change(rr.predicted_X.astype(float),other)>REPLAY:raise ValueError("Reduced baseline replay")
            met=profile_metrics(measured,other,other);p2=comp_prior[(comp_prior.species==name)&(comp_prior.stage=="baseline")]
            if len(p2)!=1:raise ValueError("Reduced D18 profile absent")
            err=max(abs(met[k]-float(p2.iloc[0][k]))/(1. if k=="nrmse" else max(float(other.max()),1e-8)) for k in ("nrmse","predicted_peak_X","bias_X"))
            if err>REPLAY or relative_profile_change(pf,other)>GRID:raise ValueError("Reduced comparator gate")
            out["comparator"].append(dict(species=name,status="structural_control_no_solve",n=len(z),baseline_nrmse=met["nrmse"],baseline_replay=err,grid_change=relative_profile_change(pf,other),**native_metrics(r2["extra"],name,lo,hi)))
        for v in CUBE:
            f,e=[vals[g,v] for g in LEVELS];grid=relative_profile_change(f,e)
            row=profile_metrics(measured,b,e,other)
            if name=="CH3":row.update(native_metrics(state["extra",v],name,lo,hi))
            out["profiles"].append(dict(species=name,vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],grid_change=grid,grid_pass=grid<=GRID,axis_replay=replay,**row))
            fineadd,fi=additive({w:vals["fine",w] for w in CUBE},v);add,ei=additive({w:vals["extra",w] for w in CUBE},v)
            add_nrmse=float(np.sqrt(np.mean((add-measured)**2))/max(measured.max(),1e-12))
            terms=dict(additive_profile_nrmse=add_nrmse,actual_minus_additive_nrmse=row["nrmse"]-add_nrmse,**finite_resolution(fi,ei,noise,scale))
            out["interactions"].append(dict(species=name,vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],**terms))
            if name=="CH3":
                out["ch3_vertices"].append(dict(vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],**row,**terms))
                for i,loc in enumerate(r.source_locator):out["ch3_points"].append(dict(vertex=key(v),source_locator=loc,z_m=float(z[i]),measured_X=float(measured[i]),fine_X=float(f[i]),extra_X=float(e[i]),additive_X=float(add[i]),rmech2_X=float(other[i])))
    if len(out["comparator"])!=1:raise ValueError("Missing CH3 comparator")
    gates=dict(profile_grid_pass=all(q["grid_pass"] for q in out["profiles"]),rate_grid_pass=all(q["grid_pass"] for q in out["family_budgets"] if q["grid_gate_required"]),control_pass=all(q["pass_gate"] for q in out["controls"]),max_native_CH3_control=max_native,max_rate_control=max_control_rate,max_axis_replay=max_replay,max_profile_control=max(q["error"] for q in out["controls"] if q["metric"].startswith("sampled_")))
    return gates,out

def run(dataset,registry,prior,d7archive,d18raw,isolated,output):
    reg,old,cases,points,profiles=inputs(dataset,registry,prior,d7archive)
    status=[];allrows={k:[] for k in TABLES}
    for label in reg["donors"]:
      for cid in reg["cases"]:
        ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d18raw/slot;comp=d18raw/f"RMech2__{cid}"
        try:
            prev,members=pinned(base,reg,old,label,cid);cm,cmembers=pinned(comp,reg,old,"RMech2",cid)
            m=json.loads((folder/"manifest.json").read_text());manifest_check(m,prev,cm,registry,members,cmembers,label,cid)
            where=lambda df,lab:df[(df.mechanism==lab)&(df.case_id==cid)]
            gates,result=audit(folder,base,comp,cases[cid],m,prev,cm,where(points,label),where(points,"RMech2"),where(profiles,label),where(profiles,"RMech2"))
            accepted=all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","control_pass"));expected="pass" if accepted else "numerical_gate_failed"
            if m["status"]!=expected:raise ValueError("Status mismatch")
            for k,rr in result.items():
                reported=pd.read_csv(folder/(k+".csv"),float_precision="round_trip")
                recomputed=pd.read_csv(io.StringIO(pd.DataFrame(rr).to_csv(index=False)),float_precision="round_trip")
                pd.testing.assert_frame_equal(reported,recomputed,check_exact=False,rtol=1e-10,atol=1e-15,check_dtype=False)
                allrows[k].extend(dict(**ident,accepted=accepted,**r) for r in rr)
            status.append(dict(**ident,status=expected,**gates))
        except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
            status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,rr in dict(status=status,**allrows).items():pd.DataFrame(rr).to_csv(output/(k+".csv"),index=False)
    summary=dict(expected_slots=20,passes=sum(q["status"]=="pass" for q in status),numerical_gate_failures=sum(q["status"]=="numerical_gate_failed" for q in status),missing_or_inadmissible=sum(q["status"]=="missing_or_inadmissible" for q in status),planned_new_states=20*len(LEVELS)*len(new_plan()),inherited_axis_states=20*len(LEVELS)*len(INHERITED),reduced_baseline_states=5*len(LEVELS),rmech2_interventions=0,baseline_mechanisms_unchanged=True,no_rate_fitting=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","prior","d7archive","d18raw","isolated","output"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
