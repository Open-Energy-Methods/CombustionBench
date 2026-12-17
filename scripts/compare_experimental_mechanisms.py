"""Compare full matched predictions for GRI and two declared CRECK variants."""
import sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from combustion_bench.experimental_flame import errors

LABELS=("GRI30","CRECK159_first","CRECK159_last")
def main():
    root=ROOT/"results/experimental_mechanisms"
    frames={};manifests={}
    for name in LABELS:
        m=json.loads((root/name/"manifest.json").read_text());d=pd.read_csv(root/name/"predictions.csv")
        assert m["status"]=="completed" and len(d)==24 and (d.status=="pass").all()
        assert (d.mechanism==name).all() and not d.duplicated(["dataset","experiment_id","mode"]).any()
        manifests[name]=m;frames[name]=d
    for k in ("gu_source_sha256","hydrogen_source_sha256"):
        assert len({m[k] for m in manifests.values()})==1
    d=pd.concat(frames.values(),ignore_index=True)
    rows=[]
    for (dataset,mode,mechanism),g in d.groupby(["dataset","mode","mechanism"]):
        rows.append(dict(dataset=dataset,mode=mode,mechanism=mechanism,condition_status=g.condition_status.iloc[0],n_below_thermo_min=int(g.inlet_below_thermo_min.sum()),**errors(g.measured_speed_m_s,g.fine_speed_m_s)))
    pd.DataFrame(rows).to_csv(root/"metrics.csv",index=False)
    keys=["dataset","experiment_id","mode","h2_vol_pct","phi","T_unburned_K","pressure_Pa","measured_speed_m_s","condition_status"]
    p=frames[LABELS[0]][keys+["fine_speed_m_s"]].rename(columns={"fine_speed_m_s":LABELS[0]})
    for name in LABELS[1:]:
        p=p.merge(frames[name][keys+["fine_speed_m_s"]].rename(columns={"fine_speed_m_s":name}),on=keys,validate="one_to_one")
    assert len(p)==24
    for name in LABELS[1:]:
        p[name+"_minus_GRI_m_s"]=p[name]-p.GRI30
    p["last_minus_first_m_s"]=p.CRECK159_last-p.CRECK159_first
    p["last_vs_first_relative"] = p.last_minus_first_m_s/p.CRECK159_first
    assert np.isfinite(p.last_vs_first_relative).all()
    p.to_csv(root/"pairs.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False))
    print("Selected-source ambiguity sensitivity, not a statistical uncertainty interval")
    print(p.groupby(["dataset","mode"]).last_vs_first_relative.agg(["min","median","max"]).to_string())
if __name__=="__main__":main()
