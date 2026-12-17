"""Secondary-table transport comparison. No fitting and no missing-row exclusions."""
import sys,json,hashlib,platform
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.hydrogen_experiment import MODES,SCENARIOS,read_observations,solve_transport,paired_shift
from combustion_bench.experimental_flame import errors

def main():
    out=ROOT/"results/hydrogen_experiment";out.mkdir(parents=True,exist_ok=True)
    source=ROOT/"data/benchmarks/dirrenberger_secondary.csv"
    meta=json.loads(source.with_suffix(".json").read_text())
    rows=read_observations(source)
    result=[]
    # 27 nominal mode cases, 18 additional mixture-averaged condition brackets.
    # Wider domains on fixed low/high H2 lean/rich corner cases, each nominal mode.
    for row in rows:
        for scenario,modes in (("nominal",tuple(MODES)),("pressure_1bar",("mixture_averaged",)),("temperature_300K",("mixture_averaged",))):
            for mode in modes:
                expanded=scenario=="nominal" and row["h2_vol_pct"] in (30.,67.) and row["phi"] in (.8,1.2)
                rec=dict(**row,scenario=scenario,mode=mode,domain_check_requested=expanded)
                try:
                    q=solve_transport(row,mode,scenario,expanded=expanded)
                    rec.update(q);rec["status"]="pass" if q["grid_gate"] and (not expanded or q["domain_gate"]) else "numerical_gate_failed"
                    rec["residual_m_s"]=q["fine_speed_m_s"]-row["measured_speed_m_s"]
                except Exception as e:
                    rec.update(status="solver_failed",error_type=type(e).__name__,error=str(e))
                result.append(rec);pd.DataFrame(result).to_csv(out/"predictions.csv",index=False)
                print(row["experiment_id"],scenario,mode,rec["status"],rec.get("fine_speed_m_s"),flush=True)
    d=pd.DataFrame(result)
    assert len(d)==45 and not d.duplicated(["experiment_id","scenario","mode"]).any()
    n_pass=int((d.status=="pass").sum())
    gri=next((Path(x)/"gri30.yaml" for x in ct.get_data_directories() if (Path(x)/"gri30.yaml").is_file()),None)
    manifest=dict(source=meta,source_csv_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),python=platform.python_version(),cantera=ct.__version__,numpy=np.__version__,pandas=pd.__version__,gri_sha256=hashlib.sha256(gri.read_bytes()).hexdigest() if gri else None,observations=9,planned_simulation_cases=45,domain_checks=12,n_pass=n_pass,n_failed=len(d)-n_pass,condition_scenarios=SCENARIOS,status="completed" if n_pass==45 else "numerical_gate_failed")
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    if n_pass!=45:raise RuntimeError("Incomplete benchmark; no pooled scores emitted")
    metrics=[]
    nominal=d[d.scenario=="nominal"]
    for mode,g in nominal.groupby("mode"):
        metrics.append(dict(mode=mode,scope="pooled",**errors(g.measured_speed_m_s,g.fine_speed_m_s)))
        for h,q in g.groupby("h2_vol_pct"):metrics.append(dict(mode=mode,scope=f"H2_{h:g}",**errors(q.measured_speed_m_s,q.fine_speed_m_s)))
    pd.DataFrame(metrics).to_csv(out/"provisional_metrics.csv",index=False)
    p=nominal.pivot(index="experiment_id",columns="mode",values="fine_speed_m_s")
    b=d[d["mode"]=="mixture_averaged"].pivot(index="experiment_id",columns="scenario",values="fine_speed_m_s")
    pairs=[]
    for k in p.index:
        pairs.append(dict(experiment_id=k,multicomponent_vs_mixture=paired_shift(p.loc[k,"mixture_averaged"],p.loc[k,"multicomponent"]),soret_vs_multicomponent=paired_shift(p.loc[k,"multicomponent"],p.loc[k,"multicomponent_soret"]),pressure_1bar_vs_nominal=paired_shift(b.loc[k,"nominal"],b.loc[k,"pressure_1bar"]),temperature_300K_vs_nominal=paired_shift(b.loc[k,"nominal"],b.loc[k,"temperature_300K"])))
    pd.DataFrame(pairs).to_csv(out/"paired_sensitivity.csv",index=False)
    print(pd.DataFrame(metrics).to_string(index=False))
    print(pd.DataFrame(pairs).to_string(index=False))
if __name__=="__main__":main()
