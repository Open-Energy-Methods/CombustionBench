"""Isolated D5 case; checkpoint every attempt, including failed continuation."""
import argparse,json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import pandas as pd
import cantera as ct
from combustion_bench.burner_profiles import load_dataset,sha
from combustion_bench.burner_numerical_recovery import SLOTS,assess
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def main(a):
    if (a.mechanism,a.case_id) not in SLOTS:raise ValueError("Unregistered D5 slot")
    out=a.output;out.mkdir(parents=True,exist_ok=False)
    meta=dict(mechanism=a.mechanism,case_id=a.case_id)
    start=time.perf_counter();scores=[];points=[]
    manifest=dict(**meta,cantera=ct.__version__,solver_sha256=sha(ROOT/"combustion_bench/burner_numerical_recovery.py"),
                  d4_solver_sha256=sha(ROOT/"combustion_bench/burner_mechanism_comparison.py"),
                  d3_solver_sha256=sha(ROOT/"combustion_bench/burner_profiles.py"),status="started")
    def record(**r):
        r.update(elapsed_s=time.perf_counter()-start)
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    def save(): (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    save()
    stage="source"
    try:
        source,cases=load_dataset(a.dataset);manifest["source"]=source;save()
        stage="preflight"
        path,pre=resolve_mechanism(a.mechanism,a.preflight)
        manifest.update(mechanism_sha256=sha(path),preflight=pre);save()
        stage="solution"
        case=next(c for c in cases if c["case_id"]==a.case_id)
        status,scores,points=assess(case,a.mechanism,str(path),record)
    except Exception as e:
        status=dict(**meta,status="solver_failed" if stage=="solution" else "input_blocked",error_type=type(e).__name__,error=str(e),stage=stage)
        record(stage=stage,status="failed",error=str(e))
    status["wall_seconds"]=time.perf_counter()-start
    for name,rows in (("status",[status]),("profile_metrics",scores),("matched_points",points)):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    manifest["status"]=status["status"];save()
    print(json.dumps(status),flush=True)
    if status["status"]!="pass":raise RuntimeError("D5 slot not accepted; inspect saved evidence")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--dataset",type=Path,required=True);p.add_argument("--mechanism",required=True)
    p.add_argument("--case-id",required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--preflight",type=Path);main(p.parse_args())
