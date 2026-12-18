"""Audit all pilot slots, compare only complete five-way admissible profiles."""
import argparse
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from combustion_bench.burner_mechanism_comparison import PILOT_CASES,LABELS

def main(root,out,dataset):
    expected={(m,c) for m in LABELS for c in PILOT_CASES}
    source=pd.read_csv(Path(dataset)/"species.csv")
    source=source[source.case_id.isin(PILOT_CASES)].copy()
    status=[];scores=[];points=[];manifests=[]
    for label,cid in sorted(expected):
        folder=root/f"{label}__{cid}"
        if not (folder/"status.csv").is_file():
            pre_folder=root/f"conversion-{label}__{cid}"
            failed=[]
            for pre_file in pre_folder.rglob("manifest.json"):
                candidate=json.loads(pre_file.read_text())
                if candidate.get("status")=="blocked":failed.append(candidate)
            status.append(dict(mechanism=label,case_id=cid,
                               status="preflight_blocked" if failed else "missing_evidence",
                               error="; ".join(x.get("error","") for x in failed)))
            continue
        d=pd.read_csv(folder/"status.csv")
        assert len(d)==1 and d.mechanism.iloc[0]==label and d.case_id.iloc[0]==cid
        status+=d.to_dict("records")
        for filename,target in (("profile_metrics.csv",scores),("matched_points.csv",points)):
            try: x=pd.read_csv(folder/filename)
            except (FileNotFoundError,pd.errors.EmptyDataError):continue
            assert set(x.mechanism)=={label} and set(x.case_id)=={cid}
            target+=x.to_dict("records")
        if (folder/"manifest.json").is_file():manifests.append(json.loads((folder/"manifest.json").read_text()))
    d=pd.DataFrame(status);s=pd.DataFrame(scores);p=pd.DataFrame(points)
    out.mkdir(parents=True,exist_ok=False)
    d.to_csv(out/"status.csv",index=False);s.to_csv(out/"profile_metrics.csv",index=False);p.to_csv(out/"matched_points.csv",index=False)
    if manifests:
        identity={(m["source"]["raw_sha256"],m["solver_sha256"],m["base_solver_sha256"],m["cantera"]) for m in manifests}
        assert len(identity)==1
    assert len(d)==30 and not d.duplicated(["mechanism","case_id"]).any()
    if not s.empty:assert not s.duplicated(["mechanism","case_id","species"]).any()
    if not p.empty:assert not p.duplicated(["mechanism","case_id","species","source_locator"]).any()
    paired=[];coverage=[]
    for (cid,species),obs in source.groupby(["case_id","species"]):
        keys=set(obs.source_locator);eligible=[]
        for label in LABELS:
            match=s[(s.case_id==cid)&(s.species==species)&(s.mechanism==label)] if not s.empty else pd.DataFrame()
            state=match.status.iloc[0] if len(match)==1 else "missing_or_failed"
            coverage.append(dict(case_id=cid,species=species,mechanism=label,n_source=len(obs),status=state))
            if state=="pass":eligible.append(label)
        if set(eligible)!=set(LABELS) or p.empty:continue
        for label in LABELS:
            q=p[(p.case_id==cid)&(p.species==species)&(p.mechanism==label)]
            assert set(q.source_locator)==keys and (q.status=="pass").all()
            r=obs.merge(q,on="source_locator",validate="one_to_one")
            np.testing.assert_allclose(r.mole_fraction,r.measured_X,rtol=0.,atol=1e-14)
            e=r.predicted_X-r.measured_X;peak=float(r.measured_X.max())
            paired.append(dict(case_id=cid,species=species,mechanism=label,n=len(r),
                             rmse_X=float(np.sqrt(np.mean(e**2))),bias_X=float(np.mean(e)),
                             peak_normalized_rmse=float(np.sqrt(np.mean(e**2))/peak) if peak>1e-12 else None))
    c=pd.DataFrame(coverage);q=pd.DataFrame(paired)
    c.to_csv(out/"coverage.csv",index=False);q.to_csv(out/"five_way_matched_metrics.csv",index=False)
    summary=dict(planned_slots=30,returned_manifests=len(manifests),status_counts=d.groupby("mechanism").status.value_counts().unstack(fill_value=0).to_dict(orient="index"),
                 profile_coverage_counts=c.groupby("mechanism").status.value_counts().unstack(fill_value=0).to_dict(orient="index"),
                 five_way_matched_profile_groups=len(q)//len(LABELS),co_five_way_cases=[])
    if not q.empty:
        co=q[q.species=="CO"];summary["co_five_way_cases"]=sorted(co.case_id.unique().tolist())
        summary["co_five_way_metrics"]=[dict(mechanism=m,n_cases=len(g),median_rmse_X=float(g.rmse_X.median()),
                                      median_peak_normalized_rmse=float(g.peak_normalized_rmse.median()))
                                      for m,g in co.groupby("mechanism")]
    summary["status"]="complete_numerical_pilot" if (d.status=="pass").all() and len(manifests)==30 else "incomplete_or_rejected_pilot"
    summary["scope"]="Five-way paired profile metrics only; no mechanism ranking from unmatched or partial coverage"
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
    if summary["status"]!="complete_numerical_pilot":raise RuntimeError("Pilot not completely accepted; see evidence")
if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--input",type=Path,required=True);a.add_argument("--output",type=Path,required=True);a.add_argument("--dataset",type=Path,required=True)
    v=a.parse_args();main(v.input,v.output,v.dataset)
