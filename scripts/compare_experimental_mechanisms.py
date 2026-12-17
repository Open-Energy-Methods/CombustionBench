"""Aggregate only complete paired campaigns; keep source groups separate."""
import sys,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from combustion_bench.experimental_flame import errors

def main():
    root=ROOT/"results/experimental_mechanisms"
    frames=[];manifests=[]
    for name in ("GRI30","CRECK159"):
        m=json.loads((root/name/"manifest.json").read_text());d=pd.read_csv(root/name/"predictions.csv")
        assert m["status"]=="completed" and len(d)==24 and (d.status=="pass").all()
        assert (d.mechanism==name).all()
        manifests.append(m);frames.append(d)
    for k in ("gu_source_sha256","hydrogen_source_sha256"):
        assert manifests[0][k]==manifests[1][k]
    d=pd.concat(frames,ignore_index=True)
    rows=[]
    for (dataset,mode,mechanism),g in d.groupby(["dataset","mode","mechanism"]):
        rows.append(dict(dataset=dataset,mode=mode,mechanism=mechanism,condition_status=g.condition_status.iloc[0],**errors(g.measured_speed_m_s,g.fine_speed_m_s)))
    pd.DataFrame(rows).to_csv(root/"metrics.csv",index=False)
    keys=["dataset","experiment_id","mode","h2_vol_pct","phi","T_unburned_K","pressure_Pa","measured_speed_m_s","condition_status"]
    p=frames[0][keys+["fine_speed_m_s"]].merge(frames[1][keys+["fine_speed_m_s"]],on=keys,validate="one_to_one",suffixes=("_GRI","_CRECK"))
    assert len(p)==24
    p["CRECK_minus_GRI_m_s"]=p.fine_speed_m_s_CRECK-p.fine_speed_m_s_GRI
    p["CRECK_over_GRI"]=p.fine_speed_m_s_CRECK/p.fine_speed_m_s_GRI
    assert np.isfinite(p.CRECK_over_GRI).all()
    p.to_csv(root/"pairs.csv",index=False)
    print(pd.DataFrame(rows).to_string(index=False))
if __name__=="__main__":main()
