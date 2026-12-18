"""Audit D10 reaction accounts, raw native-grid rates and source-pinned replay."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.ch3_kinetic_diagnosis import (REPLAY_LIMIT,BUDGET_LIMIT,MULTIPLIER,TOP,SENS_CASE,summarize_budget,selected_channels,objective,central_log_sensitivity)
from combustion_bench.burner_profiles import relative_profile_change
from scripts.assess_burner_experimental_accuracy import load_inputs as d9_inputs
from scripts.aggregate_burner_multimechanism_continuation import LABELS,mechanism_identity,source_identity,digest,read_csv

def inputs(dataset,archive,d9reg,registry):
    reg=json.loads(registry.read_text())
    if (reg["protocol"],reg["replay_limit"],reg["budget_grid_limit"],reg["perturbation_multiplier"],reg["top_sensitivity_reactions"],reg["sensitivity_case"])!=("D10_CH3_budget_v1",REPLAY_LIMIT,BUDGET_LIMIT,MULTIPLIER,TOP,SENS_CASE):raise ValueError("Protocol mismatch")
    if digest(archive)!=reg["archive_sha256"] or digest(d9reg)!=reg["d9_registry_sha256"]:raise ValueError("D9 evidence mismatch")
    d9,status,profiles,points,_,source,cases=d9_inputs(dataset,archive,d9reg)
    if reg["source"]!=d9["source"] or reg["cases"]!=d9["expected_strict_cases"]:raise ValueError("Source or case registry mismatch")
    return reg,status,points,source,cases

def manifest_identity(m,reg,label,case):
    want=dict(protocol=reg["protocol"],mechanism=label,case_id=case,cantera=reg["cantera"],archive_sha256=reg["archive_sha256"],**reg["solver_hashes"],
              solver_sha256=digest(ROOT/"combustion_bench/ch3_kinetic_diagnosis.py"))
    for k,v in want.items():
        if m.get(k)!=v:raise ValueError("Manifest mismatch: "+k)
    if source_identity(m["source"])!=reg["source"] or mechanism_identity(m)!=reg["mechanisms"][label] or m["mechanism_sha256"]!=m["preflight"]["converted_sha256"]:raise ValueError("Mechanism/source mismatch")

def replay_audit(raw,reference):
    if len(raw)!=len(reference) or raw.source_locator.duplicated().any() or reference.source_locator.duplicated().any() or set(raw.source_locator)!=set(reference.source_locator):raise ValueError("Replay source-cell mismatch")
    r=reference.set_index("source_locator");p=raw.set_index("source_locator").loc[r.index]
    if not p.species.equals(r.species) or not p.status.equals(r.status):raise ValueError("Replay species or status mismatch")
    for k in ("z_m","measured_X"):
        if not np.allclose(p[k].astype(float),r[k].astype(float),rtol=1e-13,atol=1e-18):raise ValueError("Replay source value mismatch")
    out=[]
    for name in sorted(set(r.species)):
        a=r[r.species==name];b=p.loc[a.index]
        if set(a.status)=={"unsupported_species"}:
            if any(str(x)!="" for x in b.predicted_X):raise ValueError("Unsupported prediction")
            continue
        if set(a.status)!={"pass"}:raise ValueError("Original rejected species cannot enter D10")
        change=relative_profile_change(a.predicted_X.astype(float).to_numpy(),b.predicted_X.astype(float).to_numpy())
        out.append(dict(species=name,n=len(a),replay_change=change,replay_gate=bool(change<=REPLAY_LIMIT)))
    if not out or not any(x["species"]=="CH3" for x in out):raise ValueError("Missing supported CH3")
    return out

def load_budget(folder,source):
    meta=read_csv(folder/"reaction_metadata.csv")
    if len(meta)==0 or meta.reaction_index.duplicated().any():raise ValueError("Reaction identity mismatch")
    rows=[]
    for r in meta.to_dict("records"):
        r["reaction_index"]=int(r["reaction_index"])
        for k in ("reactant_CH3","product_CH3"):r[k]=float(r[k])
        if min(r["reactant_CH3"],r["product_CH3"])<0 or r["reactant_CH3"]+r["product_CH3"]<=0:raise ValueError("Invalid CH3 stoichiometry")
        rows.append(r)
    states=[]
    for level in ("fine","extra"):
        with np.load(folder/("rates_"+level+".npz"),allow_pickle=False) as z:states.append({k:z[k] for k in z.files})
    ch3=source[source.species=="CH3"];lo=float(ch3.z_m.astype(float).min());hi=float(ch3.z_m.astype(float).max())
    budgets,channels=summarize_budget(*states,rows,lo,hi)
    return states,rows,budgets,channels,lo,hi

def compare_reported(path,rows,keys):
    actual=read_csv(path);a=actual.set_index(keys,drop=False)
    if not a.index.is_unique or len(a)!=len(rows):raise ValueError("Reported roster mismatch")
    for r in rows:
        key=tuple(str(r[k]) for k in keys) if len(keys)>1 else str(r[keys[0]])
        for k,v in r.items():
            w=a.loc[key,k]
            if isinstance(v,bool):
                if str(v).lower()!=str(w).lower():raise ValueError("Reported gate mismatch")
            elif isinstance(v,(float,int)):
                if not math.isclose(v,float(w),rel_tol=1e-10,abs_tol=1e-13):raise ValueError("Reported numeric mismatch")
            elif str(v)!=str(w):raise ValueError("Reported value mismatch")

def sensitivity_results(data,channels,reference,lo,hi):
    z=data["z"];base=data["base"];fixed=data["fixed_base"];s=reference[reference.species=="CH3"].sort_values("z_m",key=lambda x:x.astype(float))
    coord=s.z_m.astype(float).to_numpy();m=s.measured_X.astype(float).to_numpy()
    peak_z=float(coord[np.argmax(np.interp(coord,z,base))]);replay=relative_profile_change(base,fixed)
    if replay>REPLAY_LIMIT:raise ValueError("Fixed-grid self replay failed")
    out=[]
    for c in selected_channels(channels):
        i=c["reaction_index"];low=data.get(f"low_{i}");high=data.get(f"high_{i}")
        row=dict(reaction_index=i,equation=c["equation"],gross_share=c["gross_share"],fixed_replay_change=replay,peak_z_m=peak_z)
        if low is None or high is None:
            out.append(dict(**row,status="missing_or_failed_perturbation"));continue
        L,H=objective(z,low,lo,hi,peak_z),objective(z,high,lo,hi,peak_z)
        if np.asarray(low).shape!=z.shape or np.asarray(high).shape!=z.shape:raise ValueError("Sensitivity mesh mismatch")
        rmse=lambda v:float(np.sqrt(np.mean((np.interp(coord,z,v)-m)**2))/max(m))
        out.append(dict(**row,status="pass",log_sensitivity_peak=central_log_sensitivity(L["fixed_sample_peak_X"],H["fixed_sample_peak_X"]),
                        log_sensitivity_window_integral=central_log_sensitivity(L["window_integral_X_m"],H["window_integral_X_m"]),
                        nrmse_low=rmse(low),nrmse_high=rmse(high),nrmse_baseline=rmse(base)))
    return out

def run(dataset,archive,d9reg,registry,isolated,output):
    reg,original_status,points,_,_=inputs(dataset,archive,d9reg,registry)
    temperatures=read_csv(dataset/"temperature.csv")
    status=[];allbud=[];allrxn=[];sens=[];families=[]
    for case in reg["cases"]:
        for label in LABELS:
            meta=dict(mechanism=label,case_id=case);folder=isolated/f"{label}__{case}"
            try:
                m=json.loads((folder/"manifest.json").read_text());manifest_identity(m,reg,label,case)
                if set(original_status[(original_status.mechanism==label)&(original_status.case_id==case)].status)!={"pass"}:raise ValueError("Original case not accepted")
                ref=points[(points.mechanism==label)&(points.case_id==case)]
                replay=replay_audit(read_csv(folder/"replay_points.csv"),ref)
                if not all(r["replay_gate"] for r in replay):raise ValueError("Baseline replay gate failed")
                states,rxn,budgets,channels,lo,hi=load_budget(folder,ref)
                if len(rxn)!=m["native_CH3_channels"] or any(not 0<=r["reaction_index"]<m["n_reactions"] for r in rxn):raise ValueError("Native reaction roster mismatch")
                t=temperatures[temperatures.case_id==case].sort_values("hab_mm",key=lambda x:x.astype(float))
                tz=t.hab_mm.astype(float).to_numpy()/1000.;tt=t.T_K.astype(float).to_numpy()
                for state in states:
                    z=state["z"]
                    if z.ndim!=1 or state["T"].shape!=z.shape or state["ch3"].shape!=z.shape or not np.isfinite(np.r_[state["T"],state["ch3"],z]).all():raise ValueError("Native state mismatch")
                    if abs(z[0]-tz[0])>1e-12 or abs(z[-1]-tz[-1])>1e-10 or np.max(abs(state["T"]-np.interp(z,tz,tt)))>1.:raise ValueError("Native temperature/domain mismatch")
                compare_reported(folder/"budget_summary.csv",budgets,["scope"])
                compare_reported(folder/"reaction_budget.csv",channels,["scope","reaction_index"])
                # independently bind the native CH3 state to archived measurement cells.
                q=ref[ref.species=="CH3"];pred=np.interp(q.z_m.astype(float),states[-1]["z"],states[-1]["ch3"])
                if relative_profile_change(pred,q.predicted_X.astype(float).to_numpy())>REPLAY_LIMIT:raise ValueError("Native CH3 budget state does not replay reference")
                ok=all(b["budget_gate"] for b in budgets)
                if m["status"]!=("budget_pass" if ok else "budget_grid_failed"):raise ValueError("Budget manifest status mismatch")
                st=dict(**meta,status=m["status"],max_replay=max(r["replay_change"] for r in replay),species_checked=len(replay))
                if ok:
                    allbud.extend(dict(**meta,**r) for r in budgets)
                    allrxn.extend(dict(**meta,**r) for r in channels)
                    if case==SENS_CASE:
                        try:
                            with np.load(folder/"sensitivity_ladder.npz",allow_pickle=False) as data:d={k:data[k] for k in data.files}
                            if not np.array_equal(d["z"],states[-1]["z"]) or not np.array_equal(d["base"],states[-1]["ch3"]):raise ValueError("Sensitivity baseline mismatch")
                            s=sensitivity_results(d,channels,ref,lo,hi)
                            compare_reported(folder/"sensitivity.csv",s,["reaction_index"])
                            sens.extend(dict(**meta,**r) for r in s)
                            st["sensitivity_passes"]=sum(r["status"]=="pass" for r in s)
                        except (OSError,ValueError,KeyError,TypeError,IndexError) as e:st["sensitivity_error"]=str(e)
                status.append(st)
            except (OSError,ValueError,KeyError,TypeError,AttributeError,IndexError) as e:status.append(dict(**meta,status="missing_or_inadmissible_evidence",reason=str(e)))
    frame=pd.DataFrame(allrxn)
    if len(frame):
        # Same stoichiometric key may cover multiple native channels; retain their counts.
        families=frame.groupby(["mechanism","case_id","scope","signature"]).agg(native_channels=("reaction_index","size"),production_kmol_m2_s=("production_kmol_m2_s","sum"),destruction_kmol_m2_s=("destruction_kmol_m2_s","sum"),net_kmol_m2_s=("net_kmol_m2_s","sum"),gross_share=("gross_share","sum")).reset_index().to_dict("records")
    output.mkdir(parents=True,exist_ok=True)
    for name,rows in (("status",status),("budget_summary",allbud),("reaction_budget",allrxn),("stoichiometric_family_budget",families),("sensitivity",sens)):
        pd.DataFrame(rows).to_csv(output/(name+".csv"),index=False)
    summary=dict(expected_slots=25,budget_passes=sum(x["status"]=="budget_pass" for x in status),budget_grid_failures=sum(x["status"]=="budget_grid_failed" for x in status),missing_or_inadmissible=sum(x["status"]=="missing_or_inadmissible_evidence" for x in status),sensitivity_expected=5*TOP,sensitivity_passes=sum(x["status"]=="pass" for x in sens),no_rate_fitting=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","archive","d9reg","registry","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
