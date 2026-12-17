"""Run one mechanism on a predeclared small experimental subset."""
import sys,json,hashlib,platform,urllib.request,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import pandas as pd
from combustion_bench.experimental_flame import SOURCE_URL,SOURCE_BYTES,verify_source,read_gu_workbook
from combustion_bench.hydrogen_experiment import read_observations
from combustion_bench.experimental_mechanisms import select_gu,solve,MODES

def main(label):
    out=ROOT/"results"/"experimental_mechanisms"/label;out.mkdir(parents=True,exist_ok=True)
    cache=ROOT/"data/experiments";cache.mkdir(parents=True,exist_ok=True)
    source=cache/"methaneflame_py.xlsx"
    if source.exists():raw=source.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE_URL,timeout=90) as r:raw=r.read(SOURCE_BYTES+1)
    digest=verify_source(raw);source.write_bytes(raw)
    gu=[dict(**r,condition_status="source_matched") for r in select_gu(read_gu_workbook(source))]
    hsource=ROOT/"data/benchmarks/dirrenberger_secondary.csv"
    h=[dict(**r,dataset="Dirrenberger_secondary",T_unburned_K=298.,pressure_Pa=101325.,condition_status="provisional_assumption") for r in read_observations(hsource)]
    if label=="GRI30":
        path=next((Path(d)/"gri30.yaml" for d in ct.get_data_directories() if (Path(d)/"gri30.yaml").is_file()),None)
        if path is None:raise RuntimeError("GRI source missing")
        mech=str(path.resolve())
    else:
        policy={"CRECK159_first":"first","CRECK159_last":"last"}[label]
        path=ROOT/f"data/mechanisms/CRECK159_transport_{policy}.yaml"
        m=json.loads((ROOT/"results/creck_transport"/policy/"manifest.json").read_text())
        if m["policy"]!=policy or m["status"]!="preflight_passed" or hashlib.sha256(path.read_bytes()).hexdigest()!=m["converted_sha256"]:raise RuntimeError("Transport preflight or integrity failed")
        mech=str(path.resolve())
    gas=ct.Solution(mech)
    records=[]
    for row in gu+h:
        for mode in ("mixture_averaged",) if row["dataset"]=="NIST_SHCDB_gu00" else tuple(MODES):
            rec=dict(**row,mechanism=label,mode=mode,thermo_min_K=float(gas.min_temp),inlet_below_thermo_min=bool(row["T_unburned_K"]<gas.min_temp))
            try:
                q=solve(row,mech,mode);rec.update(q)
                rec["status"]="pass" if q["grid_gate"] else "numerical_gate_failed"
            except Exception as e:rec.update(status="solver_failed",error_type=type(e).__name__,error=str(e))
            records.append(rec);pd.DataFrame(records).to_csv(out/"predictions.csv",index=False)
            print(label,row["experiment_id"],mode,rec["status"],rec.get("fine_speed_m_s"),flush=True)
    d=pd.DataFrame(records);assert len(d)==24 and not d.duplicated(["dataset","experiment_id","mode"]).any()
    n=int((d.status=="pass").sum())
    manifest=dict(mechanism=label,mechanism_sha256=hashlib.sha256(Path(mech).read_bytes()).hexdigest(),gu_source_sha256=digest,hydrogen_source_sha256=hashlib.sha256(hsource.read_bytes()).hexdigest(),python=platform.python_version(),cantera=ct.__version__,gu_rows=6,hydrogen_rows=9,planned_cases=24,n_pass=n,n_failed=24-n,status="completed" if n==24 else "numerical_gate_failed")
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    if n!=24:raise RuntimeError("Incomplete mechanism assessment")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mechanism",choices=["GRI30","CRECK159_first","CRECK159_last"],required=True);main(p.parse_args().mechanism)
