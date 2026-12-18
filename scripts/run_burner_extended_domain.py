"""Run a single isolated D8 original replay + extended-domain ladder."""
import argparse,json,sys,time
from pathlib import Path
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.burner_profiles import load_dataset,sha
from combustion_bench.burner_condition_continuation import ANCHOR
from combustion_bench.burner_extended_domain import OUTLET_CASE,tail_ladders,raw_ladder
from scripts.run_burner_mechanism_pilot import resolve_mechanism
from scripts.aggregate_burner_extended_domain import inputs,manifest_identity,audit,LABELS,read_csv

def run(a):
    out=a.output;out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    meta=dict(mechanism=a.mechanism,case_id=OUTLET_CASE)
    manifest=dict(**meta,protocol="D8_extended_domain_v1",cantera=ct.__version__,status="started",
                  solver_sha256=sha(ROOT/"combustion_bench/burner_extended_domain.py"))
    for tag,file in (("d7","burner_multimechanism_continuation.py"),("d6","burner_condition_continuation.py"),("d5","burner_numerical_recovery.py"),("d4","burner_mechanism_comparison.py"),("d3","burner_profiles.py")):
        manifest[tag+"_solver_sha256"]=sha(ROOT/"combustion_bench"/file)
    def save():(out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-start
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="input";scores=[]
    try:
        reg,src,source,baseline=inputs(a.dataset,a.registry,a.reference)
        manifest.update(source=src,original_reference_sha256=reg["original_reference_sha256"])
        path,pre=resolve_mechanism(a.mechanism,a.preflight)
        manifest.update(mechanism_sha256=sha(path),preflight=pre);manifest_identity(manifest,reg,a.mechanism);save()
        _,cases=load_dataset(a.dataset);case=next(c for c in cases if c["case_id"]==OUTLET_CASE);anchor=next(c for c in cases if c["case_id"]==ANCHOR)
        stage="solution"
        states=tail_ladders(anchor,case,str(path),record)
        raw=pd.DataFrame(raw_ladder(case,a.mechanism,states))
        raw.to_csv(out/"raw_ladder.csv",index=False)
        stage="audit"
        status,scores=audit(read_csv(out/"raw_ladder.csv"),source,baseline[baseline.mechanism==a.mechanism],a.mechanism)
    except Exception as e:
        status=dict(**meta,status="input_blocked" if stage=="input" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    status["wall_seconds"]=time.perf_counter()-start
    pd.DataFrame([status]).to_csv(out/"status.csv",index=False)
    pd.DataFrame(scores).to_csv(out/"profile_metrics.csv",index=False)
    manifest["status"]=status["status"];save();print(json.dumps(status),flush=True)
    if manifest["status"]!="extended_pass":raise RuntimeError("D8 extended case not accepted")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",choices=LABELS,required=True);p.add_argument("--preflight",type=Path)
    for n in ("dataset","registry","reference","output"):p.add_argument("--"+n,type=Path,required=True)
    run(p.parse_args())
