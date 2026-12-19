"""Independent D16 audit from pinned D12 states and native perturbation arrays."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.abstraction_response import *
from scripts.aggregate_radical_pool_factorial import sha,unpack,pinned,mechanism_identity,source_identity
from combustion_bench.burner_profiles import load_dataset

def inputs(dataset,registry,d12prior,d15prior,d10archive,d7archive):
    reg=json.loads(registry.read_text())
    for k,v in dict(protocol=PROTOCOL,families=list(FAMILIES),log_steps=list(STEPS),states=list(STATES),replay_gate=REPLAY,grid_gate=GRID,rate_grid_gate=RATE_GRID,rate_replay_gate=RATE_REPLAY,response_relative_gate=RESPONSE_REL,response_floor=RESPONSE_FLOOR,restore_relative_gate=RESTORE_REL,reduced_baseline_donor="GRI30",d12_run=50409021310,d15_run=50484807206).items():
        if reg[k]!=v:raise ValueError("D16 protocol mismatch: "+k)
    for k,p in (( "d12_archive",d12prior/"d12_aggregate_artifact.zip"),("d12_provenance",d12prior/"provenance.json"),("d15_archive",d15prior/"d15_aggregate_artifact.zip"),("d15_provenance",d15prior/"provenance.json"),("d15_registry",ROOT/"data/benchmarks/d15_family_nested_identity.json"),("d10_archive",d10archive),("d7_archive",d7archive)):
        if sha(p)!=reg[k+"_sha256"]:raise ValueError("Prior identity mismatch: "+k)
    prior=json.loads((d12prior/"provenance.json").read_text());d15=json.loads((d15prior/"provenance.json").read_text())
    old=json.loads((ROOT/"data/benchmarks/d15_family_nested_identity.json").read_text());donors=old["donors"];cases=old["cases"]
    if reg["mechanisms"]!=donors+[old["reduced"]] or reg["cases"]!=cases:raise ValueError("Changed registered roster")
    pairs={f"{m}__{c}" for m in donors for c in cases}
    for prov,runid,base,filename in ((prior,reg["d12_run"],d12prior,"d12_aggregate_artifact.zip"),(d15,reg["d15_run"],d15prior,"d15_aggregate_artifact.zip")):
        if set(prov["baseline_member_sha256"])!=pairs or prov["workflow_run"]!=runid or not prov["independent_table_match"]:raise ValueError("Prior provenance incomplete")
        with zipfile.ZipFile(base/filename) as z:
            summary=json.loads(z.read("summary.json"));status=pd.read_csv(io.BytesIO(z.read("status.csv")))
        if summary!=dict(expected_pairs=20,passes=20,grid_failures=0,missing_or_inadmissible=0,baseline_mechanisms_unchanged=True) or len(status)!=20 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in donors for c in cases}:raise ValueError("Prior incomplete")
    with zipfile.ZipFile(d10archive) as z:
        summary=json.loads(z.read("summary.json"));budgets=pd.read_csv(io.BytesIO(z.read("reaction_budget.csv")),float_precision="round_trip",keep_default_na=False)
        if summary["budget_passes"]!=25 or summary["missing_or_inadmissible"]!=0:raise ValueError("D10 incomplete")
    with zipfile.ZipFile(d7archive) as z:points=pd.read_csv(io.BytesIO(z.read("matched_points.csv")),float_precision="round_trip",keep_default_na=False)
    source,source_cases=load_dataset(dataset)
    if source_identity(source)!=reg["source"]:raise ValueError("Experimental source mismatch")
    return reg,prior,source,{c["case_id"]:c for c in source_cases},points,budgets

def parent(base,reg,prior,source,label,cid):
    donor=reg["reduced_baseline_donor"] if label=="RMech2" else label
    old,members=pinned(base,prior,source,donor,cid)
    tag="b" if label=="RMech2" else "a";which="reduced" if tag=="b" else "donor"
    identity=old[which+"_identity"];rows=old[which+"_reactions"]
    if identity["mechanism"]!=label or target_roster(rows)!=reg["targets"][label]:raise ValueError("Native roster mismatch")
    return tag,identity,rows,members

def raw_native(base,level,tag):
    r=unpack(base/(level+".npz"))
    return {k:r[tag+"_"+k] for k in ("z","T","X","species")}

def report_state(raw,native,case,roster,n,stage):
    z,T,X,Y,names=[raw[k] for k in ("z","T","X","Y","species")]
    if not np.array_equal(z,native["z"]) or not np.array_equal(names,native["species"]):raise ValueError("Changed native grid/species")
    if X.shape!=(len(names),len(z)) or Y.shape!=X.shape or T.shape!=z.shape or not all(np.isfinite(v).all() for v in (X,Y,T,z)):raise ValueError("Invalid native state")
    temp=float(np.max(abs(T-np.interp(z,case["z_m"],case["T_K"]))))
    if raw["density"].shape!=z.shape or raw["velocity"].shape!=z.shape or not np.isfinite(raw["density"]).all() or not np.isfinite(raw["velocity"]).all() or np.min(raw["density"])<=0:raise ValueError("Invalid flow")
    mass=float(np.max(abs(raw["density"]*raw["velocity"]-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"])
    closure=float(max(np.max(abs(X.sum(axis=0)-1.)),np.max(abs(Y.sum(axis=0)-1.))))
    if temp>1 or mass>1e-4 or closure>1e-6 or np.min(Y)<-1e-8:raise ValueError("Raw state gate")
    if not np.allclose(raw["boundary"],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12) or not np.allclose(raw["inlet_X"],[case["composition"].get(k,0.) for k in names],rtol=1e-12,atol=1e-14):raise ValueError("Boundary mismatch")
    ids,factor=stage_info(stage,roster);all_ids=sum([roster[k] for k in FAMILIES],[])
    if not np.array_equal(raw["target_indices"],all_ids) or float(raw["log_factor"])!=factor or not np.array_equal(raw["multipliers"],multiplier(n,ids,factor)):raise ValueError("Intervention vector mismatch")
    for k in ("forward","reverse"):
        if raw[k].shape!=(len(all_ids),len(z)) or not np.isfinite(raw[k]).all():raise ValueError("Invalid target rates")
    corr=float(raw["normalization_correction"])
    if not 0<=corr<=1e-6:raise ValueError("Normalization gate")
    return dict(mass_residual=mass,composition_residual=closure,fixed_temperature_residual_K=temp,rate_state_correction=corr)

def predict(raw,name,z):return np.interp(z,raw["z"],raw["X"][raw["species"].tolist().index(name)])

def audit(folder,base,tag,case,rows,n,reference,budgets):
    roster=target_roster(rows);all_ids=sum([roster[k] for k in FAMILIES],[]);lookup={r["reaction_index"]:r for r in rows}
    states={};numeric=[];profiles=[];sample=[];sensitivity=[];rates=[];responses=[]
    for level in LEVELS:
        native=raw_native(base,level,tag);validate_state(native,case)
        for stage in STATES:
            raw=unpack(folder/f"{level}__{stage}.npz");diag=report_state(raw,native,case,roster,n,stage);states[level,stage]=raw
            if stage=="baseline":
                replay=max(relative_profile_change(a,b) for a,b in zip(native["X"],raw["X"],strict=True))
                if replay>REPLAY:raise ValueError("D12 native profile replay gate")
            else:replay=None
            numeric.append(dict(grid=level,stage=stage,grid_points=len(raw["z"]),native_replay=replay,**diag))
    if len(states["extra","baseline"]["z"])<=len(states["fine","baseline"]["z"]):raise ValueError("Not refined")
    c3=reference[reference.species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    # all three native family budgets at all intervention states, including cross responses
    for family in FAMILIES:
        ids=roster[family];ix=[all_ids.index(i) for i in ids]
        a=[lookup[i]["reactant_CH3"] for i in ids];b=[lookup[i]["product_CH3"] for i in ids]
        for scope,l,h in (("original_domain",case["z_m"][0],case["z_m"][-1]),("measured_CH3_window",lo,hi)):
            archived=budgets[(budgets.scope==scope)&budgets.reaction_index.isin(ids)]
            if sorted(archived.reaction_index)!=sorted(ids):raise ValueError("D10 target roster mismatch")
            expected=archived[["production_kmol_m2_s","destruction_kmol_m2_s","net_kmol_m2_s"]].sum(axis=0).to_numpy()
            for stage in STATES:
                vals=[]
                for level in LEVELS:
                    r=states[level,stage];v=directional_rates(r["forward"][ix],r["reverse"][ix],a,b)
                    vals.append(np.array([window_integral(r["z"],q.sum(axis=0),l,h) for q in v]))
                f,e=vals;grid=float(np.max(abs(f-e))/max(np.max(abs(f[:2])),np.max(abs(e[:2])),1e-30))
                replay=float(np.max(abs(e-expected))/max(np.max(abs(expected[:2])),1e-30)) if stage=="baseline" else None
                if replay is not None and replay>RATE_REPLAY:raise ValueError("D10 baseline family budget replay gate")
                rates.append(dict(family=family,scope=scope,stage=stage,production=float(e[0]),destruction=float(e[1]),net=float(e[2]),grid_change=grid,grid_pass=grid<=RATE_GRID,baseline_replay=replay))
    species=states["extra","baseline"]["species"].tolist()
    for name in sorted(set(reference.species)):
        r=reference[reference.species==name].sort_values("source_locator")
        if name not in species:
            if set(r.status)!={"unsupported_species"}:raise ValueError("Changed species support")
            continue
        if set(r.status)!={"pass"}:raise ValueError("Rejected baseline")
        z=r.z_m.astype(float).to_numpy();measured=r.measured_X.astype(float).to_numpy();orig=r.predicted_X.astype(float).to_numpy()
        if r.source_locator.duplicated().any():raise ValueError("Duplicate measured cell")
        values={(g,s):predict(raw,name,z) for (g,s),raw in states.items()};baseline=values["extra","baseline"]
        replay=relative_profile_change(orig,baseline)
        if replay>REPLAY:raise ValueError("D7/D9 measured-cell baseline replay gate")
        scale=max(float(np.max(abs(baseline))),1e-8)
        for stage in STATES:
            f,e=[values[g,stage] for g in LEVELS];grid=relative_profile_change(f,e)
            row=profile_metrics(measured,baseline,e)
            if name=="CH3":row.update(native_metrics(states["extra",stage],name,lo,hi))
            profiles.append(dict(species=name,stage=stage,n=len(z),grid_change=grid,grid_pass=grid<=GRID,baseline_replay=replay,**row))
            for i,loc in enumerate(r.source_locator):sample.append(dict(species=name,stage=stage,source_locator=loc,z_m=float(z[i]),measured_X=float(measured[i]),fine_X=float(f[i]),extra_X=float(e[i])))
        for family in FAMILIES:
            slopes={(g,h):central(values[g,f"{family}__plus_{suffix}"],values[g,f"{family}__minus_{suffix}"],h,scale) for g in LEVELS for h,suffix in zip(STEPS,("05","10"),strict=True)}
            rest=max(float(np.max(abs(values[g,f"{family}__{side}_restored"]-values[g,"baseline"]))/scale) for g in LEVELS for _,side in BRANCHES)
            diag=response_diagnosis(slopes["fine",.05],slopes["extra",.05],slopes["extra",.10],rest)
            sens=slopes["extra",.05];idx=int(np.argmax(abs(sens)))
            sensitivity.append(dict(species=name,family=family,baseline_scale_X=scale,max_signed_derivative=float(sens[idx]),max_derivative_z_m=float(z[idx]),restoration_change=rest,**diag))
            # Scalar responses: derivative of NRMSE and sampled peak; native CH3 area & peak.
            for metric in ("nrmse","sampled_peak_X","window_peak_X","window_integral_X_m"):
                if metric in ("window_peak_X","window_integral_X_m") and name!="CH3":continue
                if metric=="nrmse":vals={k:float(np.sqrt(np.mean((v-measured)**2))/max(measured.max(),1e-12)) for k,v in values.items()};norm=1.
                elif metric=="sampled_peak_X":vals={k:float(v.max()) for k,v in values.items()};norm=scale
                else:vals={k:native_metrics(r,name,lo,hi)[metric] for k,r in states.items()};norm=max(abs(vals["extra","baseline"]),1e-30)
                d={(g,h):float(central(vals[g,f"{family}__plus_{suffix}"],vals[g,f"{family}__minus_{suffix}"],h,norm)) for g in LEVELS for h,suffix in zip(STEPS,("05","10"),strict=True)}
                noise=max(abs(vals[g,f"{family}__{side}_restored"]-vals[g,"baseline"])/norm for g in LEVELS for _,side in BRANCHES)
                q=response_diagnosis(d["fine",.05],d["extra",.05],d["extra",.10],noise)
                responses.append(dict(species=name,family=family,metric=metric,normalization=norm,baseline=vals["extra","baseline"],derivative=d["extra",.05],fine_derivative=d["fine",.05],wide_derivative=d["extra",.10],**q))
    if not any(r["species"]=="CH3" for r in sensitivity):raise ValueError("Missing CH3 response")
    native_rest=max(relative_profile_change(states[g,"baseline"]["X"][states[g,"baseline"]["species"].tolist().index("CH3")],states[g,f"{family}__{side}_restored"]["X"][states[g,"baseline"]["species"].tolist().index("CH3")]) for g in LEVELS for family in FAMILIES for _,side in BRANCHES)
    gates=dict(profile_grid_pass=all(r["grid_pass"] for r in profiles),rate_grid_pass=all(r["grid_pass"] for r in rates),restoration_pass=native_rest<=REPLAY and max(r["restoration_change"] for r in sensitivity)<=REPLAY,max_native_CH3_restoration=native_rest)
    return gates,dict(numerical=numeric,profiles=profiles,sampled_points=sample,sensitivity=sensitivity,responses=responses,family_budgets=rates)

def manifest_check(m,reg,registry,old,rows,members,label,cid):
    expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d12_members=members,solver_sha256=sha(ROOT/"combustion_bench/abstraction_response.py"),registry_sha256=sha(registry),cantera=old["cantera"],roster=rows)
    if any(m.get(k)!=v for k,v in expected.items()):raise ValueError("D16 manifest identity mismatch")
    new=m["identity"]
    if new["mechanism"]!=label or mechanism_identity(new)!=mechanism_identity(old) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Mechanism identity mismatch")
    n=reg["reaction_counts"][label]
    if m["n_reactions"]!=n:raise ValueError("Mechanism count mismatch")
    return n

def run(dataset,registry,d12prior,d15prior,d10archive,d7archive,d12raw,isolated,output):
    reg,prior,source,cases,points,budgets=inputs(dataset,registry,d12prior,d15prior,d10archive,d7archive)
    status=[];allrows={k:[] for k in ("numerical","profiles","sampled_points","sensitivity","responses","family_budgets")}
    for label in reg["mechanisms"]:
      for cid in reg["cases"]:
        ident=dict(mechanism=label,case_id=cid);folder=isolated/f"{label}__{cid}";base=d12raw/f"{reg['reduced_baseline_donor'] if label=='RMech2' else label}__{cid}"
        try:
            tag,old,rows,members=parent(base,reg,prior,source,label,cid)
            m=json.loads((folder/"manifest.json").read_text());n=manifest_check(m,reg,registry,old,rows,members,label,cid)
            gates,result=audit(folder,base,tag,cases[cid],rows,n,points[(points.mechanism==label)&(points.case_id==cid)],budgets[(budgets.mechanism==label)&(budgets.case_id==cid)])
            accepted=all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","restoration_pass"));wanted="pass" if accepted else "numerical_gate_failed"
            if m["status"]!=wanted:raise ValueError("Status mismatch")
            for k,rr in result.items():
                reported=pd.read_csv(folder/(k+".csv"),float_precision="round_trip",keep_default_na=False)
                # Blank optional values in CSV correspond to absent values in rows.
                pd.testing.assert_frame_equal(reported,pd.DataFrame(rr).fillna(""),check_exact=False,rtol=1e-10,atol=1e-15,check_dtype=False)
                allrows[k].extend(dict(**ident,accepted=accepted,**r) for r in rr)
            status.append(dict(**ident,status=wanted,**gates))
        except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
            status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,rr in dict(status=status,**allrows).items():pd.DataFrame(rr).to_csv(output/(k+".csv"),index=False)
    summary=dict(expected_slots=25,passes=sum(x["status"]=="pass" for x in status),numerical_gate_failures=sum(x["status"]=="numerical_gate_failed" for x in status),missing_or_inadmissible=sum(x["status"]=="missing_or_inadmissible" for x in status),planned_states=25*len(LEVELS)*len(STATES),baseline_mechanisms_unchanged=True,no_rate_fitting=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","d12prior","d15prior","d10archive","d7archive","d12raw","isolated","output"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
