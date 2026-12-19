"""One D16 fixed-grid family perturbation campaign."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.abstraction_response import *
from scripts.aggregate_abstraction_response import inputs,parent,raw_native,sha,mechanism_identity,manifest_check,audit
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def run(a):
    t0=time.perf_counter();a.output.mkdir(parents=True,exist_ok=False)
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,status="started",solver_sha256=sha(ROOT/"combustion_bench/abstraction_response.py"),registry_sha256=sha(a.registry))
    def save():(a.output/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-t0
        with (a.output/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="inputs"
    try:
        reg,prior,source,cases,points,budgets=inputs(a.dataset,a.registry,a.d12prior,a.d15prior,a.d10archive,a.d7archive)
        if a.mechanism not in reg["mechanisms"] or a.case_id not in reg["cases"]:raise ValueError("Unregistered slot")
        tag,old,rows,members=parent(a.baseline,reg,prior,source,a.mechanism,a.case_id)
        path,pre=resolve_mechanism(a.mechanism,a.preflight);new=dict(mechanism=a.mechanism,mechanism_sha256=sha(path),preflight=pre)
        gas=ct.Solution(str(path))
        m.update(identity=new,d12_members=members,cantera=ct.__version__,roster=rows,n_reactions=gas.n_reactions)
        n=manifest_check(m,reg,a.registry,old,rows,members,a.mechanism,a.case_id)
        if family_roster(gas)[-1]!=rows:raise ValueError("Exact native CH3 roster mismatch")
        save();stage="perturbation";case=cases[a.case_id]
        def save_state(level,stage,data):np.savez_compressed(a.output/f"{level}__{stage}.npz",**data)
        m["initial_state_correction"]={}
        for level in LEVELS:
            m["initial_state_correction"][level]=campaign(case,str(path),raw_native(a.baseline,level,tag),rows,level,save_state,record)
        stage="audit"
        gates,result=audit(a.output,a.baseline,tag,case,rows,n,points[(points.mechanism==a.mechanism)&(points.case_id==a.case_id)],budgets[(budgets.mechanism==a.mechanism)&(budgets.case_id==a.case_id)])
        for k,r in result.items():pd.DataFrame(r).to_csv(a.output/(k+".csv"),index=False)
        m.update(gates);m["status"]="pass" if all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","restoration_pass")) else "numerical_gate_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="inputs" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-t0;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D16 slot not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",required=True);p.add_argument("--case-id",required=True);p.add_argument("--preflight",type=Path)
    for k in ("dataset","registry","d12prior","d15prior","d10archive","d7archive","baseline","output"):p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
