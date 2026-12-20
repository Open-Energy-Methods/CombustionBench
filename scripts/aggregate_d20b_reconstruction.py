"""Recompute D20b numerical gates, profiles, budgets and paired contrasts from raw."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.reduced_reconstruction import *
from combustion_bench.burner_profiles import load_dataset

def load(path):
    with np.load(path,allow_pickle=False) as raw:return {k:raw[k] for k in raw.files}

def check(raw,case,grid,reg,v,previous,end,coeff):
    z,T,X,Y=map(lambda k:raw[k],("z","T","X","Y"))
    if not np.array_equal(z,grid) or raw["species"].tolist()!=reg["donor_species"] or X.shape!=(30,len(z)) or Y.shape!=X.shape or T.shape!=z.shape or not all(np.isfinite(a).all() for a in (z,T,X,Y)):raise ValueError("Grid/species/state identity")
    vec=vector(reg["groups"],v)
    if not np.array_equal(raw["multipliers"],vec) or not np.array_equal(raw["factors"],v) or str(raw["previous_stage"])!=previous or bool(raw["endpoint"])!=end:raise ValueError("Continuation identity")
    for x in ("forward","reverse"):
        if raw[x].shape!=(70,len(z)) or not np.isfinite(raw[x]).all() or np.any(raw[x][vec==0]!=0):raise ValueError("Rate array/disabled channel")
    err=rateclosure(raw,coeff);corr=float(raw["normalization_correction"])
    if err>CLOSURE or not 0<=corr<=1e-6:raise ValueError("Source closure")
    u,rho=raw["velocity"],raw["density"]
    if u.shape!=z.shape or rho.shape!=z.shape or not np.isfinite(u).all() or not np.isfinite(rho).all() or np.min(rho)<=0:raise ValueError("Flow state")
    mass=float(np.max(abs(u*rho-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"])
    close=float(max(np.max(abs(X.sum(axis=0)-1)),np.max(abs(Y.sum(axis=0)-1))))
    temp=float(np.max(abs(T-np.interp(z,case["z_m"],case["T_K"]))))
    dormant=[i for i,n in enumerate(reg["donor_species"]) if n not in active_species(v,reg["reduced_species"])]
    inactive=float(np.max(abs(X[dormant]))) if dormant else 0.
    if mass>1e-4 or close>1e-6 or temp>1 or np.min(Y)<-1e-8 or inactive>1e-8:raise ValueError(f"Native state gate: mass={mass},composition={close},temperature={temp},inactive={inactive}")
    np.testing.assert_allclose(raw["boundary"],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
    np.testing.assert_allclose(raw["inlet_X"],[case["composition"].get(n,0.) for n in reg["donor_species"]],rtol=1e-12,atol=1e-14)
    return dict(mass_residual=mass,composition_residual=close,temperature_residual_K=temp,source_closure=err,rate_state_correction=corr,inactive_max_X=inactive)

def rate_error(a,b):
    return float(np.max(abs(a[:3]-b[:3]))/max(float(a[3]),float(b[3]),1e-30))

def metrics(meas,value,base,donor):
    rms=lambda q:float(np.sqrt(np.mean(q*q)))
    peak=float(np.max(meas))
    if peak<=1e-12:raise ValueError("Zero measured peak")
    result=dict(nrmse=rms(value-meas)/peak,bias_X=float(np.mean(value-meas)),measured_peak_X=peak,predicted_peak_X=float(value.max()),reduced_nrmse=rms(base-meas)/peak if base is not None else None,donor_nrmse=rms(donor-meas)/peak)
    if base is not None:
        gap=rms(base-donor);result.update(rms_gap_to_donor=rms(value-donor),rmech2_to_donor_gap_closed=1-rms(value-donor)/gap if gap>1e-12 else None)
    return result

def audit_slot(folder,prior,case,branch,reg,pre,registry):
    cid=case["case_id"];m=json.loads((folder/"manifest.json").read_text())
    if (m["protocol"],m["branch"],m["case_id"],m["status"],m["registry_sha256"],m["template_sha256"],m["preflight_sha256"],m["solver_sha256"])!=(PROTOCOL,branch,cid,"solved",sha(registry),pre["templates"][branch]["yaml_sha256"],pre["_sha256"],sha(ROOT/"scripts/run_d20b_reconstruction.py")):raise ValueError("Manifest identity")
    if len(list(folder.glob("*.npz")))!=reg["states_per_slot"]:raise ValueError("Raw state count")
    coeff=pre["ch3_coefficients"];state={};controls={};anchors={};numerical=[]
    for level in LEVELS:
        red,_=raw_anchor(prior/f"RMech2__{cid}",reg,"RMech2",cid,level)
        don,_=raw_anchor(prior/f"RMech1__{cid}",reg,"RMech1",cid,level)
        anchors[level]=(red,don)
        prev=""
        for stage,v,start,end in plan(branch):
            raw=load(folder/f"{level}__{stage}.npz")
            diag=check(raw,case,red["z"],reg,v,prev,end,coeff);prev=stage
            numerical.append(dict(grid=level,stage=stage,endpoint=end,core=v[0],peroxy=v[1],c2_excited=v[2],**diag))
            if end:
                k=key(v)
                if (level,k) not in state:state[level,k]=raw
                else:controls[level,stage]=(k,raw)
    if len(state)!=16 or len(controls)!=14:raise ValueError("Endpoint or control coverage")
    ref={name:sorted([x for x in case["observations"] if x["species"]==name],key=lambda q:q["source_locator"]) for name in sorted({x["species"] for x in case["observations"]})}
    if "CH3" not in ref:raise ValueError("No measured CH3")
    lo=min(q["z_m"] for q in ref["CH3"]);hi=max(q["z_m"] for q in ref["CH3"])
    windows={"measured_CH3_window":(lo,hi),"original_domain":(float(case["z_m"][0]),float(case["z_m"][-1]))}
    groupids=dict(reg["groups"],shared=[i for i,j in reg["common_pairs"]],all_CH3=list(range(70)))
    profiles=[];points=[];rates=[];ctrl=[];anchor_checks=[]
    for name,rows in ref.items():
        z=np.array([q["z_m"] for q in rows]);obs=np.array([q["measured_X"] for q in rows])
        base=predict(anchors["extra"][0],name,z) if name in reg["reduced_species"] else None
        donor=predict(anchors["extra"][1],name,z)
        for g in LEVELS:
            raw=state[g,key(anchor(branch))]
            native=anchors[g][0 if branch=="reduced_common" else 1]
            if name in native["species"].tolist():
                err=rel(predict(native,name,z),predict(raw,name,z))
                limit=REPLAY if branch=="reduced_common" else GRID
                anchor_checks.append(dict(grid=g,species=name,replay=err,limit=limit,pass_gate=err<=limit))
        for k in sorted({k for g,k in state}):
            f,e=[predict(state[g,k],name,z) for g in LEVELS]
            active=name in active_species(tuple(int(x) for x in k),reg["reduced_species"])
            err=rel(f,e)
            profiles.append(dict(vertex=k,core=int(k[0]),peroxy=int(k[1]),c2_excited=int(k[2]),species=name,active_network=active,grid_change=err,grid_pass=(err<=GRID or not active),**metrics(obs,e,base,donor)))
            for q,v,b,d in zip(rows,e,base if base is not None else [None]*len(e),donor,strict=True):
                points.append(dict(vertex=k,core=int(k[0]),peroxy=int(k[1]),c2_excited=int(k[2]),species=name,active_network=active,source_locator=q["source_locator"],z_m=q["z_m"],measured_X=q["measured_X"],predicted_X=v,reduced_X=b,donor_X=d))
        for (g,stage),(k,raw) in controls.items():
            active=name in active_species(tuple(int(x) for x in k),reg["reduced_species"])
            if active:
                err=rel(predict(state[g,k],name,z),predict(raw,name,z))
                ctrl.append(dict(grid=g,stage=stage,vertex=k,metric="sampled_"+name,error=err,pass_gate=err<=REPLAY))
    for (g,stage),(k,raw) in controls.items():
        j=reg["donor_species"].index("CH3");err=rel(raw["X"][j],state[g,k]["X"][j])
        ctrl.append(dict(grid=g,stage=stage,vertex=k,metric="native_CH3",error=err,pass_gate=err<=REPLAY))
    for scope,(lo,hi) in windows.items():
        arr={k:budget(raw,coeff,lo,hi) for k,raw in state.items()}
        for k in sorted({k for g,k in state}):
            for name,ids in groupids.items():
                a,b=[arr[g,k][ids].sum(axis=0) for g in LEVELS];err=rate_error(a,b)
                rates.append(dict(vertex=k,core=int(k[0]),peroxy=int(k[1]),c2_excited=int(k[2]),scope=scope,group=name,production=b[0],destruction=b[1],net=b[2],absolute_activity=b[3],grid_change=err,grid_pass=err<=RATE_GRID))
        for (g,stage),(k,raw) in controls.items():
            b=budget(raw,coeff,lo,hi)
            for name,ids in groupids.items():
                err=rate_error(arr[g,k][ids].sum(axis=0),b[ids].sum(axis=0))
                ctrl.append(dict(grid=g,stage=stage,vertex=k,metric=f"budget_{scope}_{name}",error=err,pass_gate=err<=REPLAY))
    gates=dict(profile_grid_pass=all(q["grid_pass"] for q in profiles),rate_grid_pass=all(q["grid_pass"] for q in rates),anchor_pass=all(q["pass_gate"] for q in anchor_checks),control_pass=all(q["pass_gate"] for q in ctrl))
    status="pass" if all(gates.values()) else "numerical_gate_failed"
    return dict(status=status,**gates,max_profile_grid=max(q["grid_change"] for q in profiles if q["active_network"]),max_rate_grid=max(q["grid_change"] for q in rates),max_anchor_replay=max(q["replay"] for q in anchor_checks),max_control=max(q["error"] for q in ctrl)),dict(numerical=numerical,profiles=profiles,points=points,budgets=rates,controls=ctrl,anchors=anchor_checks)

def run(dataset,registry,prior,preflight,isolated,output):
    reg=json.loads(registry.read_text());_,_,_,donor,_,_=registered(reg,ROOT/"data/mechanisms/gerasimov2023")
    pre=json.loads((preflight/"manifest.json").read_text())
    if pre["status"]!="preflight_passed" or pre["registry_sha256"]!=sha(registry):raise ValueError("Preflight identity")
    expected_coeff=[[dict(side).get("CH3",0.) for side in sides(b["equation"])] for b in donor]
    np.testing.assert_array_equal(pre["ch3_coefficients"],expected_coeff)
    pre["_sha256"]=sha(preflight/"manifest.json")
    src,cases=load_dataset(dataset)
    if {k:src[k] for k in ("raw_sha256","normalized_sha256")}!=reg["source"]:raise ValueError("Source identity")
    cases={c["case_id"]:c for c in cases}
    status=[];allrows={k:[] for k in ("numerical","profiles","points","budgets","controls","anchors")}
    for branch in BRANCHES:
      for cid in reg["cases"]:
        ident=dict(branch=branch,case_id=cid)
        try:
            s,t=audit_slot(isolated/f"{branch}__{cid}",prior,cases[cid],branch,reg,pre,registry)
            status.append(dict(**ident,**s));accepted=s["status"]=="pass"
            for k,rows in t.items():allrows[k].extend(dict(**ident,accepted=accepted,**r) for r in rows)
        except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
            status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,t in dict(status=status,**allrows).items():pd.DataFrame(t).to_csv(output/(k+".csv"),index=False)
    profiles=pd.DataFrame(allrows["profiles"])
    if not profiles.empty:
        q=profiles[profiles.species=="CH3"]
        a=q[q.branch=="reduced_common"];b=q[q.branch=="donor_common"]
        paired=a.merge(b,on=["case_id","vertex","species"],suffixes=("_reduced_common","_donor_common"))
        paired["delta_nrmse_donor_common_minus_reduced_common"]=paired.nrmse_donor_common-paired.nrmse_reduced_common
        paired.to_csv(output/"paired_CH3_contrasts.csv",index=False)
    summary=dict(protocol=PROTOCOL,expected_slots=10,passes=sum(q["status"]=="pass" for q in status),numerical_gate_failures=sum(q["status"]=="numerical_gate_failed" for q in status),missing_or_inadmissible=sum(q["status"]=="missing_or_inadmissible" for q in status),registered_flame_states=reg["registered_flame_states"],audited_raw_states=len(allrows["numerical"]),rate_fitting=False,baseline_files_unchanged=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary));return summary
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","prior","preflight","isolated","output"):p.add_argument("--"+k,type=Path,required=True)
    s=run(**vars(p.parse_args()))
    if s["passes"]!=s["expected_slots"]:raise SystemExit(1)
