"""Execute one isolated nominal mechanism/case comparison."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import pandas as pd
from combustion_bench.burner_profiles import load_dataset
from combustion_bench.burner_mechanism_comparison import PILOT_CASES,LABELS,assess

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def resolve_mechanism(label,preflight):
    if label=="GRI30":
        path=next((Path(d)/"gri30.yaml" for d in ct.get_data_directories() if (Path(d)/"gri30.yaml").is_file()),None)
        if path is None:raise RuntimeError("GRI source not found")
        return path.resolve(),dict(mechanism=label,status="built_in",converted_sha256=sha(path))
    if preflight is None:raise ValueError("Source preflight required")
    root=Path(preflight)
    m=json.loads((root/"manifest.json").read_text())
    if m["status"]!="preflight_passed":raise RuntimeError("Mechanism preflight blocked")
    if label.startswith("RMech"):
        if m["mechanism"]!=label:raise RuntimeError("Mechanism mismatch")
        path=root/(label+".yaml")
    else:
        policy=label.split("_")[-1]
        if m["policy"]!=policy:raise RuntimeError("CRECK policy mismatch")
        path=ROOT/f"data/mechanisms/CRECK159_transport_{policy}.yaml"
    if sha(path)!=m["converted_sha256"]:raise RuntimeError("Converted mechanism checksum mismatch")
    return path.resolve(),m
def main(dataset,label,case_id,out,preflight):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    source,cases=load_dataset(dataset)
    case=next(c for c in cases if c["case_id"]==case_id)
    meta=dict(mechanism=label,case_id=case_id,mode="mixture_averaged",temperature_offset_K=0.)
    m=dict(**meta,source=source,cantera=ct.__version__,solver_sha256=sha(ROOT/"combustion_bench/burner_mechanism_comparison.py"),
           base_solver_sha256=sha(ROOT/"combustion_bench/burner_profiles.py"),
           scope="nominal fixed-temperature, six predeclared cases, two domain solves")
    scores=[];points=[]
    try:
        path,pre=resolve_mechanism(label,preflight)
        m.update(mechanism_sha256=sha(path),preflight=pre)
        status,scores,points,diagnostics=assess(case,label,str(path))
        (out/"solver_diagnostics.json").write_text(json.dumps(diagnostics,indent=2)+"\n")
    except Exception as e:
        status=dict(**meta,status="solver_failed",error_type=type(e).__name__,error=str(e))
    for name,rows in (("status",[status]),("profile_metrics",scores),("matched_points",points)):
        pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    m["status"]=status["status"];(out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    print(status,flush=True)
    if status["status"]!="pass":raise RuntimeError("Pilot case not numerically accepted, evidence retained")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--dataset",type=Path,required=True);p.add_argument("--mechanism",choices=LABELS,required=True)
    p.add_argument("--case-id",choices=PILOT_CASES,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--preflight",type=Path)
    a=p.parse_args();main(a.dataset,a.mechanism,a.case_id,a.output,a.preflight)
