"""One D12 pair/condition: native states and six source evaluations on each grid."""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
import cantera as ct
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.common_state_ch3 import PROTOCOL,LEVELS,EVALS,native,aligned,family_roster,evaluate
from combustion_bench.ch3_kinetic_diagnosis import baseline_flame
from combustion_bench.burner_condition_continuation import ANCHOR
from scripts.run_burner_mechanism_pilot import resolve_mechanism
from scripts.aggregate_c2_pathway_ablation import report_state,load_state
from scripts.aggregate_common_state_ch3 import load_inputs,manifest_identity,audit_case,digest,LABELS,roster,expected_roster

def identity(d10,dataset,archive,label,cid,path,pre):
    m=dict(protocol=d10["protocol"],mechanism=label,case_id=cid,cantera=ct.__version__,archive_sha256=digest(archive),
           solver_sha256=digest(ROOT/"combustion_bench/ch3_kinetic_diagnosis.py"),source=json.loads((dataset/"manifest.json").read_text()),
           mechanism_sha256=digest(path),preflight=pre)
    for tag,file in (("d7","burner_multimechanism_continuation.py"),("d6","burner_condition_continuation.py"),("d5","burner_numerical_recovery.py"),("d4","burner_mechanism_comparison.py"),("d3","burner_profiles.py")):
        m[tag+"_solver_sha256"]=digest(ROOT/"combustion_bench"/file)
    return m

def run(a):
    out=a.output;out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    m=dict(protocol=PROTOCOL,mechanism=a.mechanism,case_id=a.case_id,reduced="RMech2",status="started",solver_sha256=digest(ROOT/"combustion_bench/common_state_ch3.py"),
        d11_archive_sha256=digest(a.d11archive),d11_provenance_sha256=digest(a.d11provenance))
    def save():(out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    def record(**r):
        r["elapsed_s"]=time.perf_counter()-start
        with (out/"attempts.jsonl").open("a") as f:f.write(json.dumps(r)+"\n")
        print(json.dumps(r),flush=True)
    save();stage="input"
    try:
        reg,prior,d10,points,cases,provenance,reactions,budgets=load_inputs(a.dataset,a.archive,a.d9reg,a.d10reg,a.d10archive,a.d11reg,a.d11archive,a.d11provenance,a.registry)
        if a.case_id not in reg["cases"] or a.mechanism not in reg["donors"]:raise ValueError("Unregistered pair")
        path,pre=resolve_mechanism(a.mechanism,a.preflight);reduced_path,reduced_pre=resolve_mechanism("RMech2",a.reduced_preflight)
        m["donor_identity"]=identity(d10,a.dataset,a.archive,a.mechanism,a.case_id,path,pre)
        m["reduced_identity"]=identity(d10,a.dataset,a.archive,"RMech2",a.case_id,reduced_path,reduced_pre)
        case=cases[a.case_id];anchor=cases[ANCHOR]
        # An absent/expired artifact may be reproduced using the original solver;
        # partial or corrupt provided artifacts must not silently become fresh runs.
        donor_dir=a.donor_dir
        if donor_dir is not None and donor_dir.is_dir() and any(donor_dir.iterdir()):
            expected=provenance["baseline_member_sha256"][f"{a.mechanism}__{a.case_id}"]
            got={n:digest(donor_dir/n) for n in expected}
            if got!=expected:raise ValueError("D11 donor member digest mismatch")
            old=json.loads((donor_dir/"manifest.json").read_text())
            if old["status"]!="pass" or old["mechanism"]!=a.mechanism or old["case_id"]!=a.case_id:raise ValueError("D11 donor mismatch")
            donor_states=[]
            for g in LEVELS:
                raw=load_state(donor_dir,g,"baseline");report_state(raw,case,prior["targets"][a.mechanism],prior["reaction_counts"][a.mechanism],1.)
                donor_states.append({k:raw[k] for k in ("z","T","X","species")})
            m.update(donor_source="pinned_D11_baseline",donor_d11_member_sha256=got)
        else:
            m["donor_source"]="fresh_original_replay";donor_states=None
        manifest_identity(m,reg,d10,a.mechanism,a.case_id);save()
        stage="baseline"
        if donor_states is None:
            _,_,s=baseline_flame(anchor,case,str(path),record);donor_states=[native(x) for x in s[-2:]]
        _,_,s=baseline_flame(anchor,case,str(reduced_path),record);reduced_states=[native(x) for x in s[-2:]]
        gases=[ct.Solution(str(path)),ct.Solution(str(reduced_path))]
        rosters=[family_roster(g) for g in gases]
        m["donor_reactions"]=rosters[0][-1];m["reduced_reactions"]=rosters[1][-1]
        for j,label in enumerate((a.mechanism,"RMech2")):
            if roster(rosters[j][-1])!=expected_roster(reactions,label,a.case_id):raise ValueError("Actual native reaction roster mismatch")
        keys=sorted({x["signature"] for r in rosters for x in r[-1]});save()
        stage="source_evaluation"
        for level,aa,bb in zip(LEVELS,donor_states,reduced_states,strict=True):
            for gas,st in zip(gases,(aa,bb),strict=True):
                if gas.species_names!=st["species"].tolist():raise ValueError("Native species order mismatch")
            z,common,omitted,corr,native_T,T,eval_inputs=aligned(aa,bb,case)
            p,d,s= evaluate(gases,rosters,keys,eval_inputs,case["pressure_Pa"])
            data=dict(z=z,common=np.array(common),omitted=omitted,normalization_correction=corr,native_T=native_T,common_T=T,families=np.array(keys),
                      evaluations=np.array(EVALS),production=p,destruction=d,intrinsic=s)
            for tag,raw in (("a",aa),("b",bb)):data.update({tag+"_"+k:v for k,v in raw.items()})
            np.savez_compressed(out/(level+".npz"),**data)
            record(stage=stage,level=level,grid_points=len(z),families=len(keys),common_species=len(common),status="pass")
        stage="audit"
        summary,families,ev,inf=audit_case(out,m,reg,case,points,reactions)
        for name,rows in (("summary",summary),("families",families),("evaluations",ev),("numerical",inf)):pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
        m["status"]="pass" if all(x["grid_pass"] for x in summary) else "decomposition_grid_failed"
    except Exception as e:
        m.update(status="input_blocked" if stage=="input" else "solver_or_audit_failed",stage=stage,error=str(e),error_type=type(e).__name__)
        record(stage=stage,status="failed",error=str(e))
    m["wall_seconds"]=time.perf_counter()-start;save();print(json.dumps(m),flush=True)
    if m["status"]!="pass":raise RuntimeError("D12 pair not accepted")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",choices=[x for x in LABELS if x!="RMech2"],required=True);p.add_argument("--case-id",required=True)
    for n in ("preflight","reduced-preflight","donor-dir"):p.add_argument("--"+n,type=Path)
    for n in ("dataset","archive","d9reg","d10reg","d10archive","d11reg","d11archive","d11provenance","registry","output"):p.add_argument("--"+n,type=Path,required=True)
    run(p.parse_args())
