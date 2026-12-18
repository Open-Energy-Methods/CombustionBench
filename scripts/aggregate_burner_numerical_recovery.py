"""Report every planned D5 slot and only exactly matched admissible anchor profiles."""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from combustion_bench.burner_numerical_recovery import SLOTS,ANCHOR,LABELS

def main(root,out,dataset,recovery_only=False):
    out.mkdir(parents=True,exist_ok=False)
    source=pd.read_csv(dataset/"species.csv");obs=source[source.case_id==ANCHOR]
    slots=tuple((m,c) for m,c in SLOTS if m=="GRI30" and c!=ANCHOR) if recovery_only else SLOTS
    statuses=[];profiles=[];points=[];manifests=[]
    for label,cid in slots:
        meta=dict(mechanism=label,case_id=cid)
        d=root/f"{label}__{cid}"
        mf=d/"manifest.json"
        if mf.is_file():
            m=json.loads(mf.read_text());assert all(m[k]==v for k,v in meta.items())
            manifests.append(m)
        if not (d/"status.csv").is_file():
            pre=root/f"conversion-{label}__{cid}"
            failed=any(json.loads(p.read_text()).get("status")=="blocked" for p in pre.rglob("manifest.json"))
            statuses.append(dict(**meta,status="preflight_blocked" if failed else "missing_or_interrupted",
                                 attempts_recorded=sum(1 for _ in (d/"attempts.jsonl").open()) if (d/"attempts.jsonl").is_file() else 0))
            continue
        r=pd.read_csv(d/"status.csv");assert len(r)==1 and all(r[k].iloc[0]==v for k,v in meta.items())
        # A pass must have matched provenance and complete per-source-cell evidence.
        if not mf.is_file() or m.get("status")!=r.status.iloc[0]:
            statuses.append(dict(**meta,status="invalid_manifest"));continue
        if r.status.iloc[0]=="pass":
            try:
                pro=pd.read_csv(d/"profile_metrics.csv")
                pt=pd.read_csv(d/"matched_points.csv")
                expected=source[source.case_id==cid]
                assert set(pro.species)==set(expected.species) and not pro.duplicated("species").any()
                assert set(pt.source_locator)==set(expected.source_locator) and not pt.duplicated("source_locator").any()
                assert (pro.status.isin(["pass","unsupported_species"])).all() and (pro[(pro.species=="CO")].status=="pass").all()
                joined=expected.merge(pt,on="source_locator",validate="one_to_one")
                np.testing.assert_allclose(joined.mole_fraction,joined.measured_X,rtol=0.,atol=1e-14)
                np.testing.assert_allclose(joined.hab_mm*.001,joined.z_m,rtol=0.,atol=1e-12)
                assert all(k in m for k in ("source","mechanism_sha256","solver_sha256","d4_solver_sha256","d3_solver_sha256","cantera"))
            except (AssertionError,ValueError,KeyError,FileNotFoundError,pd.errors.EmptyDataError):
                statuses.append(dict(**meta,status="invalid_pass_evidence"));continue
        statuses.extend(r.to_dict("records"))
        for file,target in (("profile_metrics.csv",profiles),("matched_points.csv",points)):
            try:q=pd.read_csv(d/file)
            except (FileNotFoundError,pd.errors.EmptyDataError):continue
            assert all(set(q[k])=={v} for k,v in meta.items());target.extend(q.to_dict("records"))
    s=pd.DataFrame(statuses);p=pd.DataFrame(profiles);q=pd.DataFrame(points)
    assert len(s)==len(slots) and not s.duplicated(["mechanism","case_id"]).any()
    if not p.empty:assert not p.duplicated(["mechanism","case_id","species"]).any()
    if not q.empty:assert not q.duplicated(["mechanism","case_id","species","source_locator"]).any()
    ids={(m["source"]["raw_sha256"],m["cantera"],m["solver_sha256"],m["d4_solver_sha256"],m["d3_solver_sha256"])
         for m in manifests if "source" in m}
    assert len(ids)<=1
    coverage=[];matched=[]
    for spec,g in (obs.iloc[0:0] if recovery_only else obs).groupby("species"):
        eligible=[]
        for label in LABELS:
            x=p[(p.case_id==ANCHOR)&(p.mechanism==label)&(p.species==spec)] if not p.empty else pd.DataFrame()
            state=x.status.iloc[0] if len(x)==1 else "unavailable"
            coverage.append(dict(case_id=ANCHOR,species=spec,mechanism=label,status=state,n_source=len(g)))
            if state=="pass":eligible.append(label)
        if set(eligible)!=set(LABELS) or q.empty:continue
        for label in LABELS:
            pts=q[(q.case_id==ANCHOR)&(q.species==spec)&(q.mechanism==label)]
            assert set(pts.source_locator)==set(g.source_locator) and (pts.status=="pass").all()
            r=g.merge(pts,on="source_locator",validate="one_to_one")
            np.testing.assert_allclose(r.mole_fraction,r.measured_X,rtol=0.,atol=1e-14)
            np.testing.assert_allclose(r.hab_mm*.001,r.z_m,rtol=0.,atol=1e-12)
            e=r.predicted_X-r.measured_X;m=float(r.measured_X.max())
            matched.append(dict(case_id=ANCHOR,species=spec,mechanism=label,n=len(r),
                                rmse_X=float(np.sqrt(np.mean(e**2))),bias_X=float(np.mean(e)),
                                peak_normalized_rmse=float(np.sqrt(np.mean(e**2))/m) if m>1e-12 else None))
    c=pd.DataFrame(coverage);m=pd.DataFrame(matched)
    for name,data in (("status",s),("profile_metrics",p),("matched_points",q),("anchor_coverage",c),("five_way_anchor_metrics",m)):
        data.to_csv(out/(name+".csv"),index=False)
    summary=dict(planned_slots=len(slots),returned_manifests=len(manifests),
                 counts=s.status.value_counts().to_dict(),gri_counts=s[s.mechanism=="GRI30"].status.value_counts().to_dict(),
                 five_way_matched_anchor_species=sorted(m.species.unique().tolist()) if not m.empty else [],
                 scope="Five failed GRI conditions only; no new anchor comparison" if recovery_only else "One common anchor only; no overall mechanism ranking or experimental validation",
                 status="complete_numerical_ladder" if (s.status=="pass").all() else "incomplete_or_rejected")
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary,indent=2))
    if summary["status"]!="complete_numerical_ladder":raise RuntimeError("D5 not fully accepted")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--dataset",type=Path,required=True);p.add_argument("--recovery-only",action="store_true");a=p.parse_args();main(a.input,a.output,a.dataset,a.recovery_only)
