"""One isolated original-domain D10 reaction-budget, with optional sensitivities."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.burner_profiles import load_dataset,sha,at_points
from combustion_bench.burner_condition_continuation import ANCHOR
from combustion_bench.burner_numerical_recovery import fixed_checkpoint
from combustion_bench.ch3_kinetic_diagnosis import baseline_flame,reaction_metadata,collect,selected_channels,fixed_perturbation,SENS_CASE,MULTIPLIER
from scripts.run_burner_mechanism_pilot import resolve_mechanism
from scripts.aggregate_ch3_kinetic_diagnosis import inputs,manifest_identity,replay_audit,load_budget,sensitivity_results,read_csv,LABELS

def run(a):
    out=a.output;out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    m=dict(mechanism=a.mechanism,case_id=a.case_id,protocol="D10_CH3_budget_v1",cantera=ct.__version__,status="started",
           solver_sha256=sha(ROOT/"combustion_bench/ch3_kinetic_diagnosis.py"),archive_sha256=sha(a.archive))
    for tag,file in (("d7","burner_multimechanism_continuation.py"),("d6","burner_condition_continuation.py"),("d5","burner_numerical_recovery.py"),("d4","burner_mechanism_comparison.py"),("d3","burner_profiles.py")):
        m[tag+"_solver_sha256"]=sha(ROOT/"combustion_bench"/file)
    def save():(out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-start
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="input"
    try:
        reg,status,points,_,_=inputs(a.dataset,a.archive,a.d9reg,a.registry)
        if a.case_id not in reg["cases"] or set(status[(status.mechanism==a.mechanism)&(status.case_id==a.case_id)].status)!={"pass"}:raise ValueError("D7 strict original case required")
        m["source"]=json.loads((a.dataset/"manifest.json").read_text())
        path,pre=resolve_mechanism(a.mechanism,a.preflight)
        m.update(mechanism_sha256=sha(path),preflight=pre);manifest_identity(m,reg,a.mechanism,a.case_id);save()
        _,cases=load_dataset(a.dataset);case=next(c for c in cases if c["case_id"]==a.case_id);anchor=next(c for c in cases if c["case_id"]==ANCHOR)
        ref=points[(points.mechanism==a.mechanism)&(points.case_id==a.case_id)]
        stage="solution";gas,f,states=baseline_flame(anchor,case,str(path),record)
        checkpoint=fixed_checkpoint(f);state=states[-1]
        stage="replay";replay=[]
        for r in ref.to_dict("records"):
            name=r["species"];supported=name in state["species_names"]
            if supported!=(r["status"]=="pass"):raise ValueError("Source support changed")
            replay.append(dict(source_locator=r["source_locator"],species=name,z_m=r["z_m"],measured_X=r["measured_X"],status=r["status"],predicted_X=float(at_points(state,name,[float(r["z_m"])])[0]) if supported else ""))
        pd.DataFrame(replay).to_csv(out/"replay_points.csv",index=False)
        metrics=replay_audit(read_csv(out/"replay_points.csv"),ref)
        pd.DataFrame(metrics).to_csv(out/"replay_metrics.csv",index=False)
        if not all(r["replay_gate"] for r in metrics):raise RuntimeError("Archived profile replay gate failed")
        stage="budget";ids,react,prod,meta=reaction_metadata(gas)
        m["native_CH3_channels"]=len(ids);m["n_reactions"]=gas.n_reactions
        pd.DataFrame(meta).to_csv(out/"reaction_metadata.csv",index=False)
        for level,s in zip(("fine","extra"),states[-2:],strict=True):
            np.savez_compressed(out/("rates_"+level+".npz"),**collect(gas,s,case["pressure_Pa"],ids,react,prod))
        raw,_,budgets,channels,lo,hi=load_budget(out,ref)
        pd.DataFrame(budgets).to_csv(out/"budget_summary.csv",index=False)
        pd.DataFrame(channels).to_csv(out/"reaction_budget.csv",index=False)
        m["status"]="budget_pass" if all(b["budget_gate"] for b in budgets) else "budget_grid_failed";save()
        if a.case_id==SENS_CASE and m["status"]=="budget_pass":
            stage="sensitivity"
            try:
                def profile(s):return np.array(s["X"][s["species_names"].index("CH3")])
                base=fixed_perturbation(case,str(path),checkpoint,None,1.)
                raw_s=dict(z=raw[-1]["z"],base=raw[-1]["ch3"],fixed_base=profile(base))
                for row in selected_channels(channels):
                    i=row["reaction_index"]
                    for key,mult in (("low",1./MULTIPLIER),("high",MULTIPLIER)):
                        try:
                            result=fixed_perturbation(case,str(path),checkpoint,i,mult)
                            raw_s[f"{key}_{i}"]=profile(result)
                            record(stage=stage,reaction_index=i,multiplier=mult,status="pass")
                        except Exception as e:record(stage=stage,reaction_index=i,multiplier=mult,status="failed",error=str(e))
                        np.savez_compressed(out/"sensitivity_ladder.npz",**raw_s)
                sens=sensitivity_results(raw_s,channels,ref,lo,hi)
                pd.DataFrame(sens).to_csv(out/"sensitivity.csv",index=False)
                m["sensitivity_passes"]=sum(r["status"]=="pass" for r in sens)
            except Exception as e:
                m["sensitivity_error"]=str(e);record(stage=stage,status="failed",error=str(e))
    except Exception as e:
        m.update(status="input_blocked" if stage=="input" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-start;save();print(json.dumps(m),flush=True)
    if m["status"]!="budget_pass":raise RuntimeError("D10 budget not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",choices=LABELS,required=True);p.add_argument("--case-id",required=True);p.add_argument("--preflight",type=Path)
    for n in ("dataset","archive","d9reg","registry","output"):p.add_argument("--"+n,type=Path,required=True)
    run(p.parse_args())
