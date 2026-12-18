"""Isolated D7 mechanism case or GRI outlet diagnostic, with full provenance."""
import argparse,json,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import pandas as pd
import cantera as ct
from combustion_bench.burner_profiles import load_dataset,sha
from combustion_bench.burner_multimechanism_continuation import SLOTS,ANCHOR,OUTLET_CASE,assess,tail_ladders,tail_metrics
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def main(a):
    if a.outlet:
        if (a.mechanism,a.case_id)!=("GRI30",OUTLET_CASE):raise ValueError("Unregistered outlet study")
    elif (a.mechanism,a.case_id) not in SLOTS:raise ValueError("Unregistered D7 slot")
    out=a.output;out.mkdir(parents=True,exist_ok=False)
    meta=dict(mechanism=a.mechanism,case_id=a.case_id)
    start=time.perf_counter();scores=[];points=[]
    manifest=dict(**meta,protocol="D7_outlet_diagnostic" if a.outlet else "D7_full_rate_condition_continuation",
                  anchor_case_id=ANCHOR,cantera=ct.__version__,
                  solver_sha256=sha(ROOT/"combustion_bench/burner_multimechanism_continuation.py"),
                  d6_solver_sha256=sha(ROOT/"combustion_bench/burner_condition_continuation.py"),
                  d5_solver_sha256=sha(ROOT/"combustion_bench/burner_numerical_recovery.py"),
                  d4_solver_sha256=sha(ROOT/"combustion_bench/burner_mechanism_comparison.py"),
                  d3_solver_sha256=sha(ROOT/"combustion_bench/burner_profiles.py"),status="started")
    def record(**r):
        r.update(elapsed_s=time.perf_counter()-start)
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    def save(): (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    save();stage="source"
    try:
        source,cases=load_dataset(a.dataset);manifest["source"]=source;save()
        stage="preflight";path,pre=resolve_mechanism(a.mechanism,a.preflight)
        manifest.update(mechanism_sha256=sha(path),preflight=pre);save()
        stage="solution"
        case=next(c for c in cases if c["case_id"]==a.case_id);anchor=next(c for c in cases if c["case_id"]==ANCHOR)
        if a.outlet:
            states=tail_ladders(anchor,case,str(path),record);scores,points=tail_metrics(case,states)
            status=dict(**meta,status="diagnostic_complete",original_rejected_species=[r["species"] for r in scores if not r["original_gate"]],
                        extended_unstable_species=[r["species"] for r in scores if not r["extended_stability"]],
                        thermal_sensitive_species=[r["species"] for r in scores if not r["terminal_stability"]])
        else:status,scores,points=assess(anchor,case,a.mechanism,str(path),record)
    except Exception as e:
        status=dict(**meta,status="solver_failed" if stage=="solution" else "input_blocked",error_type=type(e).__name__,error=str(e),stage=stage)
        record(stage=stage,status="failed",error=str(e))
    status["wall_seconds"]=time.perf_counter()-start
    for name,rows in (("status",[status]),("profile_metrics",scores),("matched_points",points)):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    manifest["status"]=status["status"];save();print(json.dumps(status),flush=True)
    if status["status"] not in ("pass","diagnostic_complete"):raise RuntimeError("D7 slot not accepted; inspect saved evidence")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--dataset",type=Path,required=True);p.add_argument("--mechanism",required=True)
    p.add_argument("--case-id",required=True);p.add_argument("--output",type=Path,required=True);p.add_argument("--preflight",type=Path)
    p.add_argument("--outlet",action="store_true");main(p.parse_args())
