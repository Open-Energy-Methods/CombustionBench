"""One isolated D11 native pathway continuation/down-and-back experiment."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.c2_pathway_ablation import PROTOCOL,GRIDS,initial_checkpoints,targets,ladder
from combustion_bench.burner_condition_continuation import ANCHOR
from scripts.run_burner_mechanism_pilot import resolve_mechanism
from scripts.aggregate_c2_pathway_ablation import load_inputs,manifest_identity,audit_case,digest,LABELS

def run(a):
    out=a.output;out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,status="started",solver_sha256=digest(ROOT/"combustion_bench/c2_pathway_ablation.py"),
        d10_aggregate_sha256=digest(a.d10archive),d10_registry_sha256=digest(a.d10reg))
    def save():(out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-start
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="input"
    try:
        reg,d10,points,target,cases=load_inputs(a.dataset,a.archive,a.d9reg,a.d10reg,a.d10archive,a.registry)
        if a.case_id not in reg["cases"] or not reg["targets"][a.mechanism]:raise ValueError("Unregistered intervention")
        path,pre=resolve_mechanism(a.mechanism,a.preflight)
        base=dict(protocol=d10["protocol"],mechanism=a.mechanism,case_id=a.case_id,cantera=ct.__version__,archive_sha256=digest(a.archive),
                  solver_sha256=digest(ROOT/"combustion_bench/ch3_kinetic_diagnosis.py"),source=json.loads((a.dataset/"manifest.json").read_text()),mechanism_sha256=digest(path),preflight=pre)
        for tag,file in (("d7","burner_multimechanism_continuation.py"),("d6","burner_condition_continuation.py"),("d5","burner_numerical_recovery.py"),("d4","burner_mechanism_comparison.py"),("d3","burner_profiles.py")):
            base[tag+"_solver_sha256"]=digest(ROOT/"combustion_bench"/file)
        m["baseline_identity"]=base;m["target_indices"]=reg["targets"][a.mechanism];manifest_identity(m,reg,d10,a.mechanism,a.case_id);save()
        gas=ct.Solution(str(path));ids=targets(gas)
        if ids!=m["target_indices"] or not all(gas.reaction(i).reversible for i in ids):raise ValueError("Reversible target roster mismatch")
        m["n_reactions"]=gas.n_reactions;m["target_equations"]=[gas.reaction(i).equation for i in ids];save()
        case=cases[a.case_id];anchor=cases[ANCHOR];stage="baseline"
        gas,checkpoints,_=initial_checkpoints(anchor,case,str(path),record)
        stage="ablation"
        def save_state(level,stage,data):np.savez_compressed(out/f"{level}__{stage}.npz",**data)
        for level,cp in zip(GRIDS,checkpoints,strict=True):ladder(case,str(path),cp,ids,level,save_state,record)
        stage="audit"
        ref=points[(points.mechanism==a.mechanism)&(points.case_id==a.case_id)];other=points[(points.mechanism=="RMech2")&(points.case_id==a.case_id)]
        tar=target[(target.mechanism==a.mechanism)&(target.case_id==a.case_id)]
        gates,profiles,rates,numeric,sample=audit_case(out,m,reg,case,ref,other,tar)
        for name,rows in (("profiles",profiles),("target_budget",rates),("numerical",numeric),("sampled_points",sample)):pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
        m.update(gates);m["status"]="pass" if all(gates[k] for k in ("profile_grid_pass","target_rate_grid_pass","reversal_pass")) else "numerical_gate_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="input" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-start;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D11 case not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",choices=[x for x in LABELS if x!="RMech2"],required=True);p.add_argument("--case-id",required=True);p.add_argument("--preflight",type=Path)
    for n in ("dataset","archive","d9reg","d10reg","d10archive","registry","output"):p.add_argument("--"+n,type=Path,required=True)
    run(p.parse_args())
