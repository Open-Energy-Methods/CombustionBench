"""Reproduce the exact inherited D18 axis CH3 donor/reduced matched-cell comparison."""
import argparse,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from scripts.aggregate_methyl_pair_removal import inputs,pinned,inherited,comparison,predict,profile_metrics,FACTORS,BASE,key,sha

def run(dataset,registry,prior,d7archive,d18raw,output):
    reg,old,cases,points,profiles=inputs(dataset,registry,prior,d7archive);out=[]
    for mechanism in reg["donors"]:
      for cid in reg["cases"]:
        base=d18raw/(mechanism+"__"+cid);comp=d18raw/("RMech2__"+cid)
        prev,_=pinned(base,reg,old,mechanism,cid);cm,_=pinned(comp,reg,old,"RMech2",cid)
        aa=inherited(base,"extra",cases[cid],prev);rm=comparison(comp,"extra",cases[cid],cm)
        def sel(m):return points[(points.mechanism==m)&(points.case_id==cid)&(points.species=="CH3")].sort_values("source_locator")
        r=sel(mechanism);rr=sel("RMech2")
        if list(r.source_locator)!=list(rr.source_locator) or set(r.status)!={"pass"} or set(rr.status)!={"pass"} or not np.array_equal(r.measured_X,rr.measured_X) or not np.array_equal(r.z_m,rr.z_m):raise ValueError("Source cells mismatch")
        z=r.z_m.astype(float).to_numpy();measured=r.measured_X.astype(float).to_numpy();b=predict(aa[BASE],"CH3",z);other=predict(rm,"CH3",z)
        for v,raw in aa.items():out.append(dict(mechanism=mechanism,case_id=cid,vertex=key(v),a_factor=FACTORS[v[0]],b_factor=FACTORS[v[1]],**profile_metrics(measured,b,predict(raw,"CH3",z),other)))
    output.mkdir(parents=True,exist_ok=True);p=output/"d18_axis_gap_replay.csv";pd.DataFrame(out).to_csv(p,index=False)
    (output/"provenance.json").write_text(json.dumps(dict(status="inherited_D18_only",d18_run=reg["d18_run"],d18_archive_sha256=reg["d18_archive_sha256"],d18_provenance_sha256=reg["d18_provenance_sha256"],d19_registry_sha256=sha(registry),table_sha256=sha(p),rows=len(out),new_D19_solves=0),indent=2)+"\n")
    print(len(out),"inherited D18 matched-cell comparisons")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","prior","d7archive","d18raw","output"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
