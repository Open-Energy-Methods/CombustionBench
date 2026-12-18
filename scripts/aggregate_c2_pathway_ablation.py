"""Recompute all D11 metrics from raw native states and pinned D10/D7 archives."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.c2_pathway_ablation import PROTOCOL,TARGET,STAGES,GRIDS,REPLAY,GRID,RATE_REPLAY,multiplier_vector,rate_budget,profile_metrics
from combustion_bench.ch3_kinetic_diagnosis import window_integral
from combustion_bench.burner_profiles import load_dataset,relative_profile_change
from scripts.aggregate_ch3_kinetic_diagnosis import inputs as d10_inputs,manifest_identity as d10_manifest,read_csv,compare_reported,digest,LABELS

def load_inputs(dataset,archive,d9reg,d10reg,d10archive,registry):
    reg=json.loads(registry.read_text())
    if (reg["protocol"],reg["target_signature"],reg["levels"],reg["rescue"],reg["grid_gate"],reg["replay_gate"],reg["rate_replay_gate"])!=(PROTOCOL,TARGET,[1.,.5,.1,0.],[.1,.5,1.],GRID,REPLAY,RATE_REPLAY):raise ValueError("D11 protocol mismatch")
    if digest(d10reg)!=reg["d10_registry_sha256"] or digest(d10archive)!=reg["d10_aggregate_sha256"] or digest(ROOT/"combustion_bench/ch3_kinetic_diagnosis.py")!=reg["d10_solver_sha256"]:raise ValueError("D10 identity mismatch")
    d10,original,points,_,_=d10_inputs(dataset,archive,d9reg,d10reg)
    if reg["cases"]!=d10["cases"]:raise ValueError("Condition mismatch")
    with zipfile.ZipFile(d10archive) as z:
        summary=json.loads(z.read("summary.json"))
        if any(summary[k]!=v for k,v in dict(expected_slots=25,budget_passes=25,budget_grid_failures=0,missing_or_inadmissible=0,sensitivity_passes=15,no_rate_fitting=True).items()):raise ValueError("D10 incomplete")
        status=read_csv(io.BytesIO(z.read("status.csv")));reactions=read_csv(io.BytesIO(z.read("reaction_budget.csv")))
    slots={(m,c) for m in LABELS for c in reg["cases"]}
    if len(status)!=25 or set(zip(status.mechanism,status.case_id))!=slots or set(status.status)!={"budget_pass"}:raise ValueError("D10 status roster mismatch")
    target=reactions[reactions.signature==TARGET].copy()
    for m,c in slots:
        a=target[(target.mechanism==m)&(target.case_id==c)]
        for scope in ("measured_CH3_window","original_domain"):
            b=a[a.scope==scope]
            if sorted(b.reaction_index.astype(int))!=reg["targets"][m]:raise ValueError("Target roster mismatch")
    if set(reg["targets"])!=set(LABELS) or reg["targets"]["RMech2"] or any(not reg["targets"][m] for m in LABELS if m!="RMech2"):raise ValueError("Unexpected control/donor roster")
    _,cases=load_dataset(dataset)
    return reg,d10,points,target,{c["case_id"]:c for c in cases}

def manifest_identity(m,reg,d10,label,case):
    want=dict(protocol=PROTOCOL,mechanism=label,case_id=case,d10_aggregate_sha256=reg["d10_aggregate_sha256"],
        d10_registry_sha256=reg["d10_registry_sha256"],solver_sha256=digest(ROOT/"combustion_bench/c2_pathway_ablation.py"),target_indices=reg["targets"][label])
    for k,v in want.items():
        if m.get(k)!=v:raise ValueError("Manifest mismatch: "+k)
    d10_manifest(m["baseline_identity"],d10,label,case)

def report_state(raw,case,ids,n_reactions,factor):
    z=raw["z"];T=raw["T"];X=raw["X"];Y=raw["Y"];names=raw["species"].tolist()
    if z.ndim!=1 or len(z)<3 or np.any(np.diff(z)<=0) or not np.isfinite(z).all() or abs(z[0]-case["z_m"][0])>1e-12 or abs(z[-1]-case["z_m"][-1])>1e-10:raise ValueError("Invalid native grid")
    if X.shape!=(len(names),len(z)) or Y.shape!=X.shape or len(names)!=len(set(names)) or "CH3" not in names or not np.isfinite(X).all() or not np.isfinite(Y).all():raise ValueError("Invalid species state")
    if T.shape!=z.shape or not np.isfinite(T).all() or np.max(abs(T-np.interp(z,case["z_m"],case["T_K"])))>1.:raise ValueError("Temperature gate")
    if raw["density"].shape!=z.shape or raw["velocity"].shape!=z.shape or not np.isfinite(raw["density"]).all() or not np.isfinite(raw["velocity"]).all() or np.min(raw["density"])<=0:raise ValueError("Invalid flow state")
    mass=float(np.max(abs(raw["density"]*raw["velocity"]-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"])
    closure=float(max(np.max(abs(X.sum(axis=0)-1.)),np.max(abs(Y.sum(axis=0)-1.))))
    if mass>1e-4 or closure>1e-6 or np.min(Y)<-1e-8:raise ValueError("Mass/composition gate")
    if raw["boundary"].shape!=(3,) or not np.allclose(raw["boundary"],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12):raise ValueError("Boundary mismatch")
    if raw["inlet_X"].shape!=(len(names),) or not np.allclose(raw["inlet_X"],[case["composition"].get(n,0.) for n in names],rtol=1e-12,atol=1e-14):raise ValueError("Inlet mismatch")
    if not np.array_equal(raw["target_indices"],ids) or not np.array_equal(raw["multipliers"],multiplier_vector(n_reactions,ids,factor)) or float(raw["factor"])!=factor:raise ValueError("Intervention vector mismatch")
    for k in ("forward","reverse"):
        if raw[k].shape!=(len(ids),len(z)) or not np.isfinite(raw[k]).all() or (factor==0 and np.any(raw[k]!=0.)):raise ValueError("Invalid native target rates")
    corr=float(raw["normalization_correction"])
    if not 0<=corr<=1e-6:raise ValueError("Kinetic projection gate")
    return mass,closure

def load_state(folder,grid,stage):
    with np.load(folder/f"{grid}__{stage}.npz",allow_pickle=False) as z:return {k:z[k] for k in z.files}

def prediction(raw,name,z):
    return np.interp(z,raw["z"],raw["X"][raw["species"].tolist().index(name)])

def audit_case(folder,m,reg,case,reference,rmech2,target):
    ids=reg["targets"][m["mechanism"]];n=int(m["n_reactions"]);states={};numerical=[]
    equations=target[target.scope=="measured_CH3_window"].assign(i=lambda x:x.reaction_index.astype(int)).sort_values("i").equation.tolist()
    if n!=reg["reaction_counts"][m["mechanism"]] or m["target_equations"]!=equations:raise ValueError("Native mechanism count/equation mismatch")
    for level in GRIDS:
        for stage,factor in STAGES:
            raw=load_state(folder,level,stage);mass,closure=report_state(raw,case,ids,n,factor)
            if stage!="baseline":
                base=states[level,"baseline"]
                if not np.array_equal(raw["z"],base["z"]) or not np.array_equal(raw["species"],base["species"]):raise ValueError("Fixed grid/species changed")
            states[level,stage]=raw
            numerical.append(dict(grid=level,stage=stage,factor=factor,grid_points=len(raw["z"]),mass_residual=mass,composition_residual=closure))
    if not np.array_equal(states["fine","baseline"]["species"],states["extra","baseline"]["species"]):raise ValueError("Grid species mismatch")
    if len(states["extra","baseline"]["z"])<=len(states["fine","baseline"]["z"]):raise ValueError("Invalid refinement ladder")
    coeffs=target[target.scope=="measured_CH3_window"].assign(i=lambda x:x.reaction_index.astype(int)).sort_values("i")
    coeff=(coeffs.reactant_CH3.astype(float).to_numpy(),coeffs.product_CH3.astype(float).to_numpy())
    c3=reference[reference.species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    rates=[]
    for stage,factor in STAGES:
        for scope,a,b in (("measured_CH3_window",lo,hi),("original_domain",float(case["z_m"][0]),float(case["z_m"][-1]))):
            f,e=[rate_budget(states[g,stage],coeff,a,b) for g in GRIDS]
            # Grid normalization by total directional target activity; at exactly zero both are zero.
            rate_grid=float(np.max(abs(f-e))/max(np.max(abs(f[:2])),np.max(abs(e[:2])),1e-30))
            archived=target[target.scope==scope][["production_kmol_m2_s","destruction_kmol_m2_s","net_kmol_m2_s"]].astype(float).sum(axis=0).to_numpy()
            replay=float(np.max(abs(e-archived))/max(np.max(abs(archived[:2])),1e-30)) if stage=="baseline" else None
            if stage=="baseline" and replay>RATE_REPLAY:raise ValueError("D10 target rate replay failed")
            rates.append(dict(stage=stage,factor=factor,scope=scope,production=float(e[0]),destruction=float(e[1]),net=float(e[2]),rate_grid_change=rate_grid,
                              rate_grid_pass=bool(rate_grid<=.05),baseline_rate_replay=replay))
    species=[];sample=[];ref=reference.sort_values("source_locator")
    for name in sorted(set(ref.species)):
        a=ref[ref.species==name];supported=name in states["extra","baseline"]["species"]
        if supported!=(set(a.status)=={"pass"}):
            if supported or set(a.status)!={"unsupported_species"}:raise ValueError("Changed observed species support")
        if not supported:continue
        z=a.z_m.astype(float).to_numpy();meas=a.measured_X.astype(float).to_numpy();original=a.predicted_X.astype(float).to_numpy()
        rb=rmech2[rmech2.species==name].set_index("source_locator")
        other=None
        if len(rb) and set(rb.status)=={"pass"}:
            if set(rb.index)!=set(a.source_locator):raise ValueError("RMech2 source-cell mismatch")
            rb=rb.loc[a.source_locator]
            if not np.allclose(rb.z_m.astype(float),z,rtol=1e-13,atol=1e-18) or not np.allclose(rb.measured_X.astype(float),meas,rtol=1e-13,atol=1e-18):raise ValueError("RMech2 source identity mismatch")
            other=rb.predicted_X.astype(float).to_numpy()
        base=prediction(states["extra","baseline"],name,z)
        if relative_profile_change(original,base)>REPLAY:raise ValueError("D7/D9 baseline replay failed")
        for stage,factor in STAGES:
            f,e=[prediction(states[g,stage],name,z) for g in GRIDS]
            grid=relative_profile_change(f,e)
            paired={"restored":"baseline","up_01":"down_01","up_05":"down_05"}.get(stage)
            reversal=relative_profile_change(e,prediction(states["extra",paired],name,z)) if paired else None
            row=profile_metrics(meas,base,e,other)
            if name=="CH3":
                raw=states["extra",stage];base_raw=states["extra","baseline"];k=raw["species"].tolist().index(name)
                area=float(window_integral(raw["z"],raw["X"][k],lo,hi));base_area=float(window_integral(base_raw["z"],base_raw["X"][k],lo,hi))
                row.update(window_integral_X_m=area,baseline_window_integral_X_m=base_area,window_integral_ratio=area/base_area if base_area>0 else None)
            species.append(dict(species=name,stage=stage,factor=factor,n=len(z),grid_change=grid,grid_pass=bool(grid<=GRID),reversal_change=reversal,reversal_pass=bool(reversal is None or reversal<=REPLAY),**row))
            for i,source in enumerate(a.source_locator):
                sample.append(dict(source_locator=source,species=name,stage=stage,factor=factor,z_m=float(z[i]),measured_X=float(meas[i]),fine_X=float(f[i]),extra_X=float(e[i])))
    if not any(r["species"]=="CH3" for r in species):raise ValueError("Missing CH3 profile")
    # Also check native (not only experimental sample) CH3 reversibility on each grid.
    native=[]
    for level in GRIDS:
        for up,down in (("up_01","down_01"),("up_05","down_05"),("restored","baseline")):
            s,t=states[level,up],states[level,down];k=s["species"].tolist().index("CH3")
            native.append(relative_profile_change(s["X"][k],t["X"][k]))
    gates=dict(profile_grid_pass=all(r["grid_pass"] for r in species),target_rate_grid_pass=all(r["rate_grid_pass"] for r in rates),
               reversal_pass=all(r["reversal_pass"] for r in species) and max(native)<=REPLAY,max_native_CH3_reversal=max(native))
    return gates,species,rates,numerical,sample

def run(dataset,archive,d9reg,d10reg,d10archive,registry,isolated,output):
    reg,d10,points,target,cases=load_inputs(dataset,archive,d9reg,d10reg,d10archive,registry)
    status=[];allprofiles=[];allrates=[];allnumeric=[];allpoints=[]
    for label in LABELS:
        for cid in reg["cases"]:
            ident=dict(mechanism=label,case_id=cid)
            if not reg["targets"][label]:
                status.append(dict(**ident,status="structural_control_no_target"));continue
            folder=isolated/f"{label}__{cid}"
            try:
                m=json.loads((folder/"manifest.json").read_text());manifest_identity(m,reg,d10,label,cid)
                ref=points[(points.mechanism==label)&(points.case_id==cid)];other=points[(points.mechanism=="RMech2")&(points.case_id==cid)]
                tar=target[(target.mechanism==label)&(target.case_id==cid)]
                gates,profiles,rates,numeric,sample=audit_case(folder,m,reg,cases[cid],ref,other,tar)
                accepted=all(gates[k] for k in ("profile_grid_pass","target_rate_grid_pass","reversal_pass"))
                wanted="pass" if accepted else "numerical_gate_failed"
                if m["status"]!=wanted:raise ValueError("Status mismatch")
                compare_reported(folder/"profiles.csv",[{k:v for k,v in r.items() if v is not None} for r in profiles],["species","stage"])
                compare_reported(folder/"target_budget.csv",[{k:v for k,v in r.items() if v is not None} for r in rates],["scope","stage"])
                compare_reported(folder/"sampled_points.csv",sample,["source_locator","stage"])
                compare_reported(folder/"numerical.csv",numeric,["grid","stage"])
                status.append(dict(**ident,status=wanted,**gates))
                for dest,rows in ((allprofiles,profiles),(allrates,rates),(allnumeric,numeric),(allpoints,sample)):
                    dest.extend(dict(**ident,accepted=accepted,**r) for r in rows)
            except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError) as e:
                status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for name,rows in (("status",status),("profiles",allprofiles),("target_budget",allrates),("numerical",allnumeric),("sampled_points",allpoints)):
        pd.DataFrame(rows).to_csv(output/(name+".csv"),index=False)
    summary=dict(expected_intervention_slots=20,structural_controls=5,passes=sum(r["status"]=="pass" for r in status),
                 numerical_gate_failures=sum(r["status"]=="numerical_gate_failed" for r in status),
                 missing_or_inadmissible=sum(r["status"]=="missing_or_inadmissible" for r in status),baseline_mechanisms_unchanged=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","archive","d9reg","d10reg","d10archive","registry","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
