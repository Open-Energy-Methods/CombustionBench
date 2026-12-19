"""One registered finite two-methyl removal campaign, no changes to source mechanisms."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.methyl_pair_removal import *
from scripts.aggregate_methyl_pair_removal import inputs,pinned,sha,inherited,manifest_check,audit
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def run(a):
    t0=time.perf_counter();a.output.mkdir(parents=True,exist_ok=False)
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,status="started",solver_sha256=sha(ROOT/"combustion_bench/methyl_pair_removal.py"),registry_sha256=sha(a.registry))
    def save():(a.output/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-t0
        with (a.output/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="inputs"
    try:
        reg,old,cases,points,profiles=inputs(a.dataset,a.registry,a.prior,a.d7archive)
        if a.mechanism not in reg["donors"]:raise ValueError("Donor only")
        prev,members=pinned(a.baseline,reg,old,a.mechanism,a.case_id);cm,cmembers=pinned(a.comparator,reg,old,"RMech2",a.case_id)
        path,pre=resolve_mechanism(a.mechanism,a.preflight);new=dict(mechanism=a.mechanism,mechanism_sha256=sha(path),preflight=pre);gas=ct.Solution(str(path))
        m.update(identity=new,d18_members=members,rmech2_members=cmembers,cantera=ct.__version__,roster=family_roster(gas)[-1],n_reactions=gas.n_reactions)
        manifest_check(m,prev,cm,a.registry,members,cmembers,a.mechanism,a.case_id)
        case=cases[a.case_id];save();stage="factorial"
        def save_state(level,stage,data):np.savez_compressed(a.output/f"{level}__{stage}.npz",**data)
        for g in LEVELS:campaign(case,str(path),inherited(a.baseline,g,case,prev),m["roster"],g,save_state,record)
        stage="audit";where=lambda df,lab:df[(df.mechanism==lab)&(df.case_id==a.case_id)]
        gates,result=audit(a.output,a.baseline,a.comparator,case,m,prev,cm,where(points,a.mechanism),where(points,"RMech2"),where(profiles,a.mechanism),where(profiles,"RMech2"))
        for k,r in result.items():pd.DataFrame(r).to_csv(a.output/(k+".csv"),index=False)
        m.update(gates);m["status"]="pass" if all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","control_pass")) else "numerical_gate_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="inputs" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-t0;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D19 slot not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",required=True);p.add_argument("--case-id",required=True);p.add_argument("--preflight",type=Path)
    for k in ("dataset","registry","prior","d7archive","baseline","comparator","output"):p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
