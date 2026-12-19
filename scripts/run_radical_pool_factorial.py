"""Evaluate the 32 hybrid states on both chemistry models at every union-grid node."""
import argparse,json,sys,time
from pathlib import Path
import cantera as ct
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.radical_pool_factorial import *
from combustion_bench.common_state_ch3 import LEVELS
from scripts.aggregate_radical_pool_factorial import inputs,pinned,sha,unpack,evaluate_audit,mechanism_identity
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def run(a):
    t0=time.perf_counter();a.output.mkdir(parents=True,exist_ok=False)
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,status="started",solver_sha256=sha(ROOT/"combustion_bench/radical_pool_factorial.py"),registry_sha256=sha(a.registry))
    def save():(a.output/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    save();stage="inputs"
    try:
        reg,prov,source,cases,refs=inputs(a.dataset,a.registry,a.prior)
        if a.mechanism not in reg["donors"] or a.case_id not in reg["cases"]:raise ValueError("Unregistered pair")
        old,members=pinned(a.baseline,prov,source,a.mechanism,a.case_id)
        if any(old[k]["cantera"]!=ct.__version__ for k in ("donor_identity","reduced_identity")):raise ValueError("Cantera version mismatch")
        resolved=[resolve_mechanism(a.mechanism,a.preflight),resolve_mechanism("RMech2",a.reduced_preflight)]
        paths=[p for p,_ in resolved]
        # CK-to-YAML serialization includes variable conversion timestamps. Verify
        # exact upstream source identity and fresh converted digest, not a byte
        # equality claim between independently timestamped YAML conversions.
        mechanisms=[dict(mechanism=label,mechanism_sha256=sha(path),preflight=pre) for label,(path,pre) in zip((a.mechanism,"RMech2"),resolved,strict=True)]
        for new,k in zip(mechanisms,("donor_identity","reduced_identity"),strict=True):
            if mechanism_identity(new)!=mechanism_identity(old[k]) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Mechanism source identity mismatch")
        m.update(d12_members=members,cantera=ct.__version__,mechanisms=mechanisms);save()
        gases=[ct.Solution(str(p)) for p in paths];case=cases[a.case_id];stage="kinetics"
        for level in LEVELS:
            raw=unpack(a.baseline/(level+".npz"))
            if any(g.species_names!=raw[f"{p}_species"].tolist() for g,p in zip(gases,("a","b"),strict=True)):raise ValueError("Species identity mismatch")
            z,T,common,A,B=projected_endpoints(raw,case);v=vertices(A,B,common)
            r,e,g=evaluate(gases,common,v,T,case["pressure_Pa"])
            diag=check_rates(r,raw,e,g)
            np.savez_compressed(a.output/(level+".npz"),z=z,T=T,common=np.array(common),groups=np.array(GROUPS),targets=np.array(TARGETS),rate_kinds=np.array(RATES),ar=v[:,common.index(BALANCE),:],rates=r,element=e,gross_closure=g)
            print(json.dumps(dict(level=level,grid_points=len(z),evaluations=2*N*len(z),**diag)),flush=True)
        stage="audit"
        rows=evaluate_audit(a.output,a.baseline,case,refs[(refs.mechanism==a.mechanism)&(refs.case_id==a.case_id)])
        for k,r in rows.items():pd.DataFrame(r).to_csv(a.output/(k+".csv"),index=False)
        m["status"]="pass" if all(r["grid_pass"] for r in rows["summary"]) else "grid_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="inputs" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
    m["wall_seconds"]=time.perf_counter()-t0;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D13 pair not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",required=True);p.add_argument("--case-id",required=True)
    for n in ("dataset","registry","prior","baseline","output","reduced-preflight"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--preflight",type=Path);run(p.parse_args())
