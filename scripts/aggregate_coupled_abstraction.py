"""Recompute factorial interactions from exact D16 axes and D17 raw states."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.coupled_abstraction import *
from scripts.aggregate_abstraction_response import report_state as old_report,predict
from scripts.aggregate_radical_pool_factorial import sha,unpack,mechanism_identity,source_identity
from combustion_bench.burner_profiles import load_dataset

def inputs(dataset,registry,prior,d7archive,axis_registry):
    r=json.loads(registry.read_text());old=json.loads((ROOT/"data/benchmarks/d16_abstraction_response_identity.json").read_text());prov=json.loads((prior/"provenance.json").read_text())
    for k,v in dict(protocol=PROTOCOL,families=list(FAMILIES),log_steps=list(STEPS),mechanisms=old["mechanisms"],cases=old["cases"],d16_run=50487865221,grid_gate=GRID,rate_grid_gate=RATE_GRID,replay_gate=REPLAY,closure_gate=CLOSURE,response_relative_gate=RESPONSE_REL,response_floor=FLOOR,noise_relative_gate=NOISE_REL).items():
        if r[k]!=v:raise ValueError("D17 registration mismatch: "+k)
    for k,p in (("d16_archive",prior/"d16_aggregate_artifact.zip"),("d16_provenance",prior/"provenance.json"),("d16_registry",ROOT/"data/benchmarks/d16_abstraction_response_identity.json"),("d16_solver",ROOT/"combustion_bench/abstraction_response.py"),("d7_archive",d7archive),("axis_registry",axis_registry)):
        if sha(p)!=r[k+"_sha256"]:raise ValueError("D17 prior hash mismatch: "+k)
    pairs={f"{m}__{c}" for m in r["mechanisms"] for c in r["cases"]};axis=json.loads(axis_registry.read_text())
    if set(axis)!=pairs or set(prov["artifacts"])!=pairs or prov["workflow_run"]!=r["d16_run"] or not prov["independent_table_match"]:raise ValueError("D16 evidence incomplete")
    for slot in pairs:
        names={"manifest.json"}|{f"{g}__{d16_stage(h,v)}.npz" for g in LEVELS for h in STEPS for v in CUBE if v not in MULTI}
        if set(axis[slot])!=names or any(axis[slot][n]!=d for n,d in prov["baseline_member_sha256"][slot].items()):raise ValueError("D16 axis pin mismatch")
    with zipfile.ZipFile(prior/"d16_aggregate_artifact.zip") as z:
        summary=json.loads(z.read("summary.json"));status=pd.read_csv(io.BytesIO(z.read("status.csv")))
        profiles=pd.read_csv(io.BytesIO(z.read("profiles.csv")),float_precision="round_trip")
    if summary!=dict(expected_slots=25,passes=25,numerical_gate_failures=0,missing_or_inadmissible=0,planned_states=950,baseline_mechanisms_unchanged=True,no_rate_fitting=True) or len(status)!=25 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in r["mechanisms"] for c in r["cases"]}:raise ValueError("D16 incomplete")
    with zipfile.ZipFile(d7archive) as z:points=pd.read_csv(io.BytesIO(z.read("matched_points.csv")),keep_default_na=False,float_precision="round_trip")
    source,cases=load_dataset(dataset)
    if source_identity(source)!=old["source"]:raise ValueError("Source identity mismatch")
    return r,old,prov,axis,{c["case_id"]:c for c in cases},points,profiles

def pinned(base,old,axis,label,cid):
    members=axis[f"{label}__{cid}"]
    if {n:sha(base/n) for n in members}!=members:raise ValueError("D16 raw axis member identity mismatch")
    m=json.loads((base/"manifest.json").read_text())
    if (m["protocol"],m["mechanism"],m["case_id"],m["status"],m["n_reactions"],m["solver_sha256"],m["registry_sha256"])!=("D16_native_abstraction_response_v1",label,cid,"pass",old["reaction_counts"][label],sha(ROOT/"combustion_bench/abstraction_response.py"),sha(ROOT/"data/benchmarks/d16_abstraction_response_identity.json")) or target_roster(m["roster"])!=old["targets"][label]:raise ValueError("D16 native manifest mismatch")
    return m,members

def axes(base,level,case,roster,n):
    raw=unpack(base/f"{level}__baseline.npz");result={}
    for h in STEPS:
        for v in CUBE:
            if v in MULTI:continue
            stage=d16_stage(h,v);state=unpack(base/f"{level}__{stage}.npz")
            old_report(state,raw,case,roster,n,stage);result[h,v]=state
    return result

def validate_new(raw,base,case,roster,n,h,v,start):
    z,T,X,Y,names=[raw[k] for k in ("z","T","X","Y","species")]
    if not np.array_equal(z,base["z"]) or not np.array_equal(names,base["species"]) or X.shape!=(len(names),len(z)) or Y.shape!=X.shape or T.shape!=z.shape or not all(np.isfinite(a).all() for a in (z,T,X,Y)):raise ValueError("Invalid native state")
    temp=float(np.max(abs(T-np.interp(z,case["z_m"],case["T_K"]))))
    if raw["density"].shape!=z.shape or raw["velocity"].shape!=z.shape or not np.isfinite(raw["density"]).all() or not np.isfinite(raw["velocity"]).all() or np.min(raw["density"])<=0:raise ValueError("Invalid flow")
    mass=float(np.max(abs(raw["density"]*raw["velocity"]-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"])
    close=float(max(np.max(abs(X.sum(axis=0)-1.)),np.max(abs(Y.sum(axis=0)-1.))))
    if temp>1 or mass>1e-4 or close>1e-6 or np.min(Y)<-1e-8:raise ValueError("Raw state gate")
    if not np.array_equal(raw["boundary"],base["boundary"]) or not np.array_equal(raw["inlet_X"],base["inlet_X"]):raise ValueError("Boundary mismatch")
    ids=sum([roster[k] for k in FAMILIES],[])
    if not np.array_equal(raw["target_indices"],ids) or not np.array_equal(raw["log_factors"],h*np.array(v)) or not np.array_equal(raw["multipliers"],multipliers(n,roster,h,v)) or str(raw["start"])!=start:raise ValueError("Intervention vector/start mismatch")
    for k in ("forward","reverse"):
        if raw[k].shape!=(len(ids),len(z)) or not np.isfinite(raw[k]).all():raise ValueError("Invalid target rates")
    corr=float(raw["normalization_correction"])
    if not 0<=corr<=1e-6:raise ValueError("Normalization gate")
    return dict(mass_residual=mass,composition_residual=close,fixed_temperature_residual_K=temp,rate_state_correction=corr)

def vertex_label(v):return ''.join({-1:"-",0:"0",1:"+"}[x] for x in v)
def term_label(t):return " × ".join(FAMILIES[i] for i in t)

def audit(folder,base,case,m,reference,prior_profiles):
    roster=target_roster(m["roster"]);n=m["n_reactions"];ids=sum([roster[k] for k in FAMILIES],[]);lookup={r["reaction_index"]:r for r in m["roster"]}
    states={};controls={};numeric=[];profiles=[];vertices=[];mixedrows=[];rates=[];pointrows=[]
    for g in LEVELS:
        aa=axes(base,g,case,roster,n);orig=aa[STEPS[0],ZERO]
        for (h,v),raw in aa.items():states[g,h,v]=raw
        for h in STEPS:
            for v in MULTI:
                raw=unpack(folder/f"{g}__{key(h,v)}.npz");i=next(i for i,x in enumerate(v) if x);start=d16_stage(h,projected(v,(i,)))
                diag=validate_new(raw,orig,case,roster,n,h,v,start);states[g,h,v]=raw;numeric.append(dict(grid=g,stage=key(h,v),grid_points=len(raw["z"]),**diag))
        for v in CORNERS:
            h=STEPS[-1];tag=key(h,v)
            for prefix,w,start in (("alt__",v,d16_stage(h,projected(v,(2,)))),("restore__",ZERO,"alt__"+tag)):
                raw=unpack(folder/f"{g}__{prefix}{tag}.npz");diag=validate_new(raw,orig,case,roster,n,h,w,start);controls[g,prefix,v]=raw;numeric.append(dict(grid=g,stage=prefix+tag,grid_points=len(raw["z"]),**diag))
    if len(states["extra",.05,ZERO]["z"])<=len(states["fine",.05,ZERO]["z"]):raise ValueError("Invalid grid ladder")
    c3=reference[reference.species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    # all native family gross/net rates at every unique vertex, including reused axes
    for family in FAMILIES:
        fids=roster[family];ix=[ids.index(i) for i in fids];a=[lookup[i]["reactant_CH3"] for i in fids];b=[lookup[i]["product_CH3"] for i in fids]
        for scope,l,higher in (("original_domain",case["z_m"][0],case["z_m"][-1]),("measured_CH3_window",lo,hi)):
            for h in STEPS:
                for v in CUBE:
                    if h==STEPS[-1] and v==ZERO:continue
                    vals=[]
                    for g in LEVELS:
                        raw=states[g,h,v];terms=directional_rates(raw["forward"][ix],raw["reverse"][ix],a,b)
                        vals.append(np.array([window_integral(raw["z"],q.sum(axis=0),l,higher) for q in terms]))
                    f,e=vals;grid=float(np.max(abs(f-e))/max(np.max(abs(f[:2])),np.max(abs(e[:2])),1e-30))
                    rates.append(dict(family=family,scope=scope,step=h,vertex=vertex_label(v),production=float(e[0]),destruction=float(e[1]),net=float(e[2]),grid_change=grid,grid_pass=grid<=RATE_GRID))
    names=states["extra",.05,ZERO]["species"].tolist();max_control=0.;max_closure=0.;max_axis=0.
    for name in sorted(set(reference.species)):
        r=reference[reference.species==name].sort_values("source_locator")
        if name not in names:
            if set(r.status)!={"unsupported_species"}:raise ValueError("Changed support")
            continue
        if set(r.status)!={"pass"} or r.source_locator.duplicated().any():raise ValueError("Invalid source rows")
        z=r.z_m.astype(float).to_numpy();measured=r.measured_X.astype(float).to_numpy();orig=r.predicted_X.astype(float).to_numpy()
        vals={k:predict(raw,name,z) for k,raw in states.items()};b=vals["extra",.05,ZERO];scale=max(float(np.max(abs(b))),1e-8);mpeak=float(measured.max())
        if relative_profile_change(orig,b)>REPLAY:raise ValueError("D7 replay gate")
        # Audit axis matched metrics against D16 aggregate, not merely raw parent hashes.
        prior=prior_profiles[prior_profiles.species==name].set_index("stage")
        err=0.;replay=0.
        for h in STEPS:
            for v in CUBE:
                if v not in MULTI:
                    stage=d16_stage(h,v);row=profile_metrics(measured,b,vals["extra",h,v])
                    for k in ("nrmse","predicted_peak_X","bias_X"):
                        err=max(err,abs(float(row[k])-float(prior.loc[stage,k]))/(1. if k=="nrmse" else scale))
        if err>1e-8:raise ValueError("D16 axis aggregate replay")
        max_axis=max(max_axis,err)
        for g in LEVELS:
            for v in CORNERS:
                for prefix,target in (("alt__",v),("restore__",ZERO)):
                    replay=max(replay,float(np.max(abs(predict(controls[g,prefix,v],name,z)-vals[g,.10,target]))/scale))
        max_control=max(max_control,replay)
        for h in STEPS:
            vf={v:vals["fine",h,v] for v in CUBE};ve={v:vals["extra",h,v] for v in CUBE}
            for v in CUBE:
                if h==STEPS[-1] and v==ZERO:continue
                f,e=vf[v],ve[v];grid=relative_profile_change(f,e)
                row=profile_metrics(measured,b,e);profiles.append(dict(species=name,step=h,vertex=vertex_label(v),grid_change=grid,grid_pass=grid<=GRID,**row))
                add,pair,triple,nonadd,close=anchored(ve,v)
                cerr=float(np.max(abs(close))/scale);max_closure=max(max_closure,cerr)
                if cerr>CLOSURE:raise ValueError("Finite factorial closure")
                if name=="CH3":
                    rms=lambda x:float(np.sqrt(np.mean((x-measured)**2))/mpeak)
                    nm=native_metrics(states["extra",h,v],name,lo,hi)
                    axn=anchored({w:np.array(rms(ve[w])) for w in CUBE},v)
                    vertices.append(dict(step=h,vertex=vertex_label(v),active=sum(x!=0 for x in v),baseline_nrmse=rms(b),nrmse=rms(e),additive_profile_nrmse=rms(add),additive_scalar_nrmse=float(axn[0]),
                        actual_minus_additive_profile_nrmse=rms(e)-rms(add),scalar_pair_term=float(axn[1]),scalar_triple_term=float(axn[2]),
                        max_abs_nonadditive_X_over_peak=float(np.max(abs(nonadd))/scale),max_abs_pair_X_over_peak=float(np.max(abs(pair))/scale),max_abs_triple_X_over_peak=float(np.max(abs(triple))/scale),closure=cerr,**nm))
                    for i,loc in enumerate(r.source_locator):pointrows.append(dict(step=h,vertex=vertex_label(v),source_locator=loc,z_m=float(z[i]),measured_X=float(measured[i]),fine_X=float(f[i]),extra_X=float(e[i]),additive_X=float(add[i]),pair_X=float(pair[i]),triple_X=float(triple[i])))
        # Interaction derivatives of measured profile vector, normalized by original peak.
        series={("profile_X",scale):vals}
        nrmse={(g,h,v):float(np.sqrt(np.mean((x-measured)**2))/mpeak) for (g,h,v),x in vals.items()}
        series["nrmse",1.]=nrmse
        if name=="CH3":
            for metric in ("window_peak_X","window_integral_X_m"):
                q={k:native_metrics(raw,name,lo,hi)[metric] for k,raw in states.items()}
                series[metric,max(abs(q["extra",.05,ZERO]),1e-30)]=q
        for (metric,norm),q in series.items():
            # For scalar native metrics use their own exact control discrepancies.
            control=replay*scale/norm if metric=="profile_X" else 0.
            if metric!="profile_X":
                for g in LEVELS:
                    for v in CORNERS:
                        for prefix,target in (("alt__",v),("restore__",ZERO)):
                            raw=controls[g,prefix,v]
                            s=float(np.sqrt(np.mean((predict(raw,name,z)-measured)**2))/mpeak) if metric=="nrmse" else native_metrics(raw,name,lo,hi)[metric]
                            control=max(control,abs(s-q[g,.10,target])/norm)
            for t in TERMS:
                d={ (g,h):mixed({v:q[g,h,v] for v in CUBE},t,h,norm) for g in LEVELS for h in STEPS}
                diag=resolution(d["fine",.05],d["extra",.05],d["extra",.10],control,len(t));v=np.asarray(d["extra",.05]).reshape(-1);i=int(np.argmax(abs(v)))
                mixedrows.append(dict(species=name,metric=metric,term=term_label(t),order=len(t),normalization=norm,derivative=float(v[i]),derivative_z_m=float(z[i]) if metric=="profile_X" else None,control_change=control,**diag))
    if not vertices:raise ValueError("Missing CH3 outcomes")
    # Full native CH3 corner-start and restoration checks, not just measured cells.
    idx=names.index("CH3")
    native_control=max(relative_profile_change(controls[g,p,v]["X"][idx],states[g,.10,w]["X"][idx]) for g in LEVELS for v in CORNERS for p,w in (("alt__",v),("restore__",ZERO)))
    gates=dict(profile_grid_pass=all(x["grid_pass"] for x in profiles),rate_grid_pass=all(x["grid_pass"] for x in rates),control_pass=max(max_control,native_control)<=REPLAY,max_control=max_control,max_native_CH3_control=native_control,max_axis_replay=max_axis,max_factorial_closure=max_closure)
    return gates,dict(numerical=numeric,profiles=profiles,ch3_vertices=vertices,mixed=mixedrows,family_budgets=rates,ch3_points=pointrows)

def manifest_check(m,old,registry,axis_registry,members,label,cid):
    want=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d16_members=members,solver_sha256=sha(ROOT/"combustion_bench/coupled_abstraction.py"),registry_sha256=sha(registry),axis_registry_sha256=sha(axis_registry),cantera=old["cantera"],roster=old["roster"],n_reactions=old["n_reactions"])
    if any(m.get(k)!=v for k,v in want.items()):raise ValueError("D17 manifest identity")
    new=m["identity"]
    if new["mechanism"]!=label or mechanism_identity(new)!=mechanism_identity(old["identity"]) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Mechanism identity")

def run(dataset,registry,prior,d7archive,axis_registry,d16raw,isolated,output):
    reg,old,prov,axis,cases,points,profiles=inputs(dataset,registry,prior,d7archive,axis_registry)
    status=[];allrows={k:[] for k in ("numerical","profiles","ch3_vertices","mixed","family_budgets","ch3_points")}
    for label in reg["mechanisms"]:
      for cid in reg["cases"]:
        ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d16raw/slot
        try:
            prev,members=pinned(base,old,axis,label,cid);m=json.loads((folder/"manifest.json").read_text());manifest_check(m,prev,registry,axis_registry,members,label,cid)
            gates,result=audit(folder,base,cases[cid],m,points[(points.mechanism==label)&(points.case_id==cid)],profiles[(profiles.mechanism==label)&(profiles.case_id==cid)])
            accept=all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","control_pass"));wanted="pass" if accept else "numerical_gate_failed"
            if m["status"]!=wanted:raise ValueError("Status mismatch")
            for k,rr in result.items():
                reported=pd.read_csv(folder/(k+".csv"),float_precision="round_trip")
                pd.testing.assert_frame_equal(reported,pd.DataFrame(rr),check_exact=False,rtol=1e-10,atol=1e-15,check_dtype=False)
                allrows[k].extend(dict(**ident,accepted=accept,**r) for r in rr)
            status.append(dict(**ident,status=wanted,**gates))
        except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
            status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,rr in dict(status=status,**allrows).items():pd.DataFrame(rr).to_csv(output/(k+".csv"),index=False)
    summary=dict(expected_slots=25,passes=sum(x["status"]=="pass" for x in status),numerical_gate_failures=sum(x["status"]=="numerical_gate_failed" for x in status),missing_or_inadmissible=sum(x["status"]=="missing_or_inadmissible" for x in status),planned_new_states=25*len(LEVELS)*(len(MULTI)*len(STEPS)+4),reused_axis_states=25*len(LEVELS)*13,baseline_mechanisms_unchanged=True,no_rate_fitting=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","prior","d7archive","axis_registry","d16raw","isolated","output"):p.add_argument("--"+k.replace("_","-"),type=Path,required=True)
    run(**vars(p.parse_args()))
