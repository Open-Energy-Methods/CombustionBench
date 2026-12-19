"""Evaluate D14 compositions on both pinned grids, using original chemistry."""
import argparse,json,sys,time
from pathlib import Path
import cantera as ct
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.nested_radical_pools import *
from combustion_bench.common_state_ch3 import LEVELS
from scripts.aggregate_nested_radical_pools import inputs,pinned,sha,unpack,audit,mechanism_identity
from scripts.run_burner_mechanism_pilot import resolve_mechanism

def run(a):
    t0=time.perf_counter();a.output.mkdir(parents=True,exist_ok=False)
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,status="started",solver_sha256=sha(ROOT/"combustion_bench/nested_radical_pools.py"),registry_sha256=sha(a.registry))
    def save():(a.output/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    save();stage="inputs"
    try:
        reg,p12,p13,source,cases,phi,inter=inputs(a.dataset,a.registry,a.d12prior,a.d13prior)
        if a.mechanism not in reg["donors"] or a.case_id not in reg["cases"]:raise ValueError("Unregistered pair")
        old12,old13,h12,h13=pinned(a.baseline,a.parent,p12,p13,source,a.mechanism,a.case_id)
        if old13["cantera"]!=ct.__version__:raise ValueError("Cantera version mismatch")
        resolved=[resolve_mechanism(a.mechanism,a.preflight),resolve_mechanism("RMech2",a.reduced_preflight)]
        mechanisms=[dict(mechanism=label,mechanism_sha256=sha(path),preflight=pre) for label,(path,pre) in zip((a.mechanism,"RMech2"),resolved,strict=True)]
        for new,prev in zip(mechanisms,old13["mechanisms"],strict=True):
            if new["mechanism"]!=prev["mechanism"] or mechanism_identity(new)!=mechanism_identity(prev) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Mechanism identity mismatch")
        m.update(d12_members=h12,d13_members=h13,cantera=ct.__version__,mechanisms=mechanisms);save()
        gases=[ct.Solution(str(p)) for p,_ in resolved];case=cases[a.case_id];stage="kinetics"
        for level in LEVELS:
            raw=unpack(a.baseline/(level+".npz"));old=unpack(a.parent/(level+".npz"))
            if any(g.species_names!=raw[f"{p}_species"].tolist() for g,p in zip(gases,("a","b"),strict=True)):raise ValueError("Species identity mismatch")
            z,T,common,A,B=projected_endpoints(raw,case);v=vertices(A,B,common)
            r,e,g=evaluate(gases,common,v,T,case["pressure_Pa"])
            diag=check_rates(r,old,e,g,z)
            np.savez_compressed(a.output/(level+".npz"),z=z,T=T,common=np.array(common),radicals=np.array(RADICALS),children=np.array(CHILDREN),rate_kinds=np.array(RATES),ar=v[:,common.index(BALANCE),:],rates=r,element=e,gross_closure=g)
            print(json.dumps(dict(level=level,grid_points=len(z),evaluations=2*N*len(z),**diag)),flush=True)
        stage="audit"
        rows=audit(a.output,a.baseline,a.parent,case,phi[(phi.mechanism==a.mechanism)&(phi.case_id==a.case_id)],inter[(inter.mechanism==a.mechanism)&(inter.case_id==a.case_id)])
        for k,r in rows.items():pd.DataFrame(r).to_csv(a.output/(k+".csv"),index=False)
        m["status"]="pass" if all(r["grid_pass"] for r in rows["summary"]) else "grid_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="inputs" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
    m["wall_seconds"]=time.perf_counter()-t0;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D14 pair not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",required=True);p.add_argument("--case-id",required=True)
    for n in ("dataset","registry","d12prior","d13prior","baseline","parent","output","reduced-preflight"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--preflight",type=Path);run(p.parse_args())
