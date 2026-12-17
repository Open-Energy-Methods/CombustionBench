"""Run measured-data-only profile campaign after original source acquisition."""
import sys,argparse,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import pandas as pd
from combustion_bench.burner_profiles import load_dataset,solve,at_points,score_profile
def main(dataset):
    out=ROOT/"results/burner_profiles";out.mkdir(parents=True,exist_ok=True)
    source,cases=load_dataset(dataset)
    status=[];scores=[];points=[]
    for case in cases:
        for mode,offset in (("mixture_averaged",0.),("mixture_averaged",-40.),("mixture_averaged",40.),("multicomponent_soret",0.)):
            meta=dict(case_id=case["case_id"],mode=mode,temperature_offset_K=offset)
            try:
                coarse,fine=solve(case,mode,offset)
                local=[]
                for name in sorted({r["species"] for r in case["observations"]}):
                    rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
                    if name not in fine["species_names"]:
                        points.extend(dict(**meta,**r,status="unsupported_species") for r in rows)
                        local.append(dict(**meta,species=name,n=len(rows),status="unsupported_species"))
                        continue
                    z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
                    a=at_points(coarse,name,z);b=at_points(fine,name,z)
                    s=score_profile(z,m,a,b)
                    local.append(dict(**meta,species=name,status="pass" if s["grid_gate"] else "numerical_gate_failed",**s))
                    points.extend(dict(**meta,**r,status="pass" if s["grid_gate"] else "numerical_gate_failed",predicted_X=float(v),residual_X=float(v-r["measured_X"])) for r,v in zip(rows,b,strict=True))
                scores.extend(local)
                passed=all(r["status"] in ("pass","unsupported_species") for r in local) and any(r["species"]=="CO" and r["status"]=="pass" for r in local)
                status.append(dict(**meta,status="pass" if passed else "numerical_gate_failed",**{k:fine[k] for k in ("grid_points","mass_flux_residual","composition_residual","fixed_temperature_residual_K")}))
            except Exception as e:
                status.append(dict(**meta,status="solver_failed",error_type=type(e).__name__,error=str(e)))
            for name,data in (("status",status),("profile_metrics",scores),("matched_points",points)):
                pd.DataFrame(data).to_csv(out/(name+".csv"),index=False)
            print(status[-1],flush=True)
    n_pass=sum(r["status"]=="pass" for r in status)
    assert len(status)==72
    m=dict(source=source,cantera=ct.__version__,solver_sha256=hashlib.sha256((ROOT/"combustion_bench/burner_profiles.py").read_bytes()).hexdigest(),cases=18,planned_runs=72,passed=n_pass,unsupported_profile_groups=sum(r["status"]=="unsupported_species" for r in scores),status="completed" if n_pass==72 else "incomplete",scope="prescribed temperature; not a temperature prediction; unsupported species retained")
    (out/"manifest.json").write_text(json.dumps(m,indent=2)+"\n")
    if n_pass!=72:raise RuntimeError("Incomplete measured profile campaign")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--dataset",type=Path,required=True);main(p.parse_args().dataset)
