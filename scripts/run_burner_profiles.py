"""Measured-data-only campaign; separate numerical and experimental diagnostics."""
import sys,argparse,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import pandas as pd
from combustion_bench.burner_profiles import (
    load_dataset,solve,at_points,score_profile,outlet_extension_case,
    relative_profile_change,accuracy_diagnostics,OUTLET_EXTENSION_FRACTION,NUMERICAL_CHANGE_LIMIT,
)
CONFIGS=(("mixture_averaged",0.),("mixture_averaged",-40.),("mixture_averaged",40.),("multicomponent_soret",0.))
def evaluate(case,mode,offset):
    meta=dict(case_id=case["case_id"],mode=mode,temperature_offset_K=offset)
    coarse,fine=solve(case,mode,offset)
    ext_coarse,ext_fine=solve(outlet_extension_case(case),mode,offset)
    scores=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        if name not in fine["species_names"]:
            points.extend(dict(**meta,**r,status="unsupported_species") for r in rows)
            scores.append(dict(**meta,species=name,n=len(rows),status="unsupported_species"))
            continue
        z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
        a=at_points(coarse,name,z);b=at_points(fine,name,z)
        ec=at_points(ext_coarse,name,z);ef=at_points(ext_fine,name,z)
        s=score_profile(z,m,a,b)
        ext_grid=relative_profile_change(ec,ef)
        outlet=relative_profile_change(b,ef)
        passed=s["grid_gate"] and ext_grid<=NUMERICAL_CHANGE_LIMIT and outlet<=NUMERICAL_CHANGE_LIMIT
        state="pass" if passed else "numerical_gate_failed"
        scores.append(dict(**meta,species=name,status=state,**s,
                           extended_grid_relative_change=ext_grid,outlet_relative_change=outlet,
                           outlet_gate=bool(outlet<=NUMERICAL_CHANGE_LIMIT),
                           extended_grid_gate=bool(ext_grid<=NUMERICAL_CHANGE_LIMIT),
                           **accuracy_diagnostics(name,m,b)))
        points.extend(dict(**meta,**r,status=state,predicted_X=float(v),
                           extended_domain_predicted_X=float(w),residual_X=float(v-r["measured_X"]))
                      for r,v,w in zip(rows,b,ef,strict=True))
    passed=all(r["status"] in ("pass","unsupported_species") for r in scores) and any(
        r["species"]=="CO" and r["status"]=="pass" for r in scores)
    keys=("grid_points","mass_flux_residual","composition_residual","fixed_temperature_residual_K")
    status=dict(**meta,status="pass" if passed else "numerical_gate_failed",
                domain_m=float(case["z_m"][-1]),
                extended_domain_m=float(ext_fine["grid_m"][-1]),
                **{k:fine[k] for k in keys},
                **{"extended_"+k:ext_fine[k] for k in keys})
    return status,scores,points

def main(dataset,out,case_id=None):
    source,cases=load_dataset(dataset)
    if case_id is not None:
        cases=[c for c in cases if c['case_id']==case_id]
        if len(cases)!=1:raise ValueError(f'Unknown case id: {case_id}')
    planned=len(cases)*len(CONFIGS)
    out=Path(out)
    # Refuse stale or partially overwritten evidence from a previous campaign.
    out.mkdir(parents=True,exist_ok=False)
    status=[];scores=[];points=[]
    for case in cases:
        for mode,offset in CONFIGS:
            try:
                result,local,matched=evaluate(case,mode,offset)
                scores.extend(local);points.extend(matched)
            except Exception as e:
                result=dict(case_id=case["case_id"],mode=mode,temperature_offset_K=offset,
                            status="solver_failed",error_type=type(e).__name__,error=str(e))
            status.append(result)
            for name,data in (("status",status),("profile_metrics",scores),("matched_points",points)):
                pd.DataFrame(data).to_csv(out/(name+".csv"),index=False)
            print(result,flush=True)
    n_pass=sum(r["status"]=="pass" for r in status)
    assert len(status)==planned
    m=dict(source=source,cantera=ct.__version__,solver_sha256=hashlib.sha256((ROOT/"combustion_bench/burner_profiles.py").read_bytes()).hexdigest(),
           cases=len(cases),case_ids=[c['case_id'] for c in cases],planned_configurations=planned,planned_domain_solves=2*planned,passed=n_pass,
           outlet_extension_fraction=OUTLET_EXTENSION_FRACTION,numerical_change_limit=NUMERICAL_CHANGE_LIMIT,
           unsupported_profile_groups=sum(r["status"]=="unsupported_species" for r in scores),
           status="completed" if n_pass==planned else "incomplete",
           scope="prescribed temperature; numerical pass is not experimental validation; accuracy bands descriptive only")
    (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    if n_pass!=planned:raise RuntimeError("Incomplete measured profile campaign")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--dataset",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True,help="New directory for an isolated run")
    p.add_argument("--case-id",help="Run one complete four-configuration case for matrix CI")
    a=p.parse_args();main(a.dataset,a.output,a.case_id)
