"""Aggregate isolated case evidence; no successful-result-only filtering."""
import argparse
import csv
import json
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
CONFIGS={("mixture_averaged",x) for x in (-40.,0.,40.)}|{("multicomponent_soret",0.)}
def main(root,out):
    expected=set(pd.read_csv(ROOT/"data/benchmarks/gerasimov_table1_cases.csv").case_id)
    statuses=[];metrics=[];points=[];manifests=[]
    for cid in sorted(expected):
        folder=root/cid
        if not (folder/"status.csv").is_file():continue
        d=pd.read_csv(folder/"status.csv")
        assert set(d.case_id)=={cid} and not d.duplicated(["mode","temperature_offset_K"]).any()
        assert set(zip(d["mode"],d.temperature_offset_K))<=CONFIGS
        statuses.extend(d.to_dict("records"))
        if (folder/"manifest.json").is_file():manifests.append(json.loads((folder/"manifest.json").read_text()))
        for name,target in (("profile_metrics.csv",metrics),("matched_points.csv",points)):
            try:rows=pd.read_csv(folder/name)
            except (FileNotFoundError,pd.errors.EmptyDataError):continue
            assert set(rows.case_id)=={cid}
            target.extend(rows.to_dict("records"))
    expected_keys={(cid,mode,off) for cid in expected for mode,off in CONFIGS}
    actual_keys={(r["case_id"],r["mode"],r["temperature_offset_K"]) for r in statuses}
    for cid,mode,off in sorted(expected_keys-actual_keys):
        statuses.append(dict(case_id=cid,mode=mode,temperature_offset_K=off,status="missing_evidence"))
    d=pd.DataFrame(statuses);m=pd.DataFrame(metrics);p=pd.DataFrame(points)
    out.mkdir(parents=True,exist_ok=False)
    d.to_csv(out/"status.csv",index=False);m.to_csv(out/"profile_metrics.csv",index=False);p.to_csv(out/"matched_points.csv",index=False)
    assert len(d)==72 and not d.duplicated(["case_id","mode","temperature_offset_K"]).any()
    if manifests:
        provenance={(x["source"]["raw_sha256"],x["solver_sha256"],x["cantera"]) for x in manifests}
        assert len(provenance)==1
    summary=dict(planned=72,cases=18,returned_statuses=len(actual_keys),completed_case_manifests=len(manifests),
                 counts=d.status.value_counts().to_dict(),profile_metric_rows=len(m),matched_point_rows=len(p))
    if not m.empty:
        summary["profile_status_counts"]=m.status.value_counts().to_dict()
        if "rmse_X" in m:
            # Only numerical passes are eligible for aggregate accuracy, but failures remain in files.
            co=m[(m.species=="CO") & (m.status=="pass")].copy()
            if not co.empty:
                summary["eligible_CO_per_configuration"]=[dict(mode=str(mode),temperature_offset_K=float(off),n_cases=len(g),
                    median_rmse_X=float(g.rmse_X.median()),median_peak_normalized_rmse=float(g.peak_normalized_rmse.median()))
                    for (mode,off),g in co.groupby(["mode","temperature_offset_K"])]
    summary["status"]="completed" if summary["counts"].get("pass",0)==72 and len(manifests)==18 else "incomplete"
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
    if summary["status"]!="completed":raise RuntimeError("Incomplete or numerically rejected campaign; inspect evidence")

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--input",type=Path,required=True)
    a.add_argument("--output",type=Path,required=True)
    v=a.parse_args();main(v.input,v.output)
