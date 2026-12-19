"""Reproduce the registered D18 pre-solve baseline partition from exact D10 raw ZIPs."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.methyl_sink_response import PARTITION,TARGETS,LEVELS,partition,budget_array,RATE_GRID
from scripts.aggregate_methyl_sink_response import inputs,pinned,sha

def run(dataset,registry,d16prior,d17prior,d10archive,d7archive,d16raw,d10prior,d10zip,output):
    r,old,cases,points,budgets,prior=inputs(dataset,registry,d16prior,d17prior,d10archive,d7archive)
    provenance=json.loads((d10prior/"provenance.json").read_text())
    if not provenance["all_five_tables_independently_reproduced"] or provenance["source_workflow_run_id"]!=50398278021:raise ValueError("D10 provenance unaccepted")
    arts={a["name"]:a for a in provenance["artifact_registry"]};out=[];pins={}
    for m in r["mechanisms"]:
      for c in r["cases"]:
        slot=m+"__"+c;prev,_=pinned(d16raw/slot,r,old,m,c);rows=prev["roster"];by=partition(rows);ix={k:[i for i,q in enumerate(rows) if q["reaction_index"] in by[k]] for k in PARTITION}
        path=d10zip/(slot+".zip");h=sha(path)
        if h!=arts[slot]["downloaded_zip_sha256"]:raise ValueError("D10 raw ZIP digest mismatch")
        pins[slot]=dict(artifact_id=arts[slot]["id"],sha256=h)
        raw=[]
        with zipfile.ZipFile(path) as z:
            for g in LEVELS:
                with np.load(io.BytesIO(z.read(f"rates_{g}.npz")),allow_pickle=False) as t:raw.append({k:t[k] for k in t.files})
            roster=pd.read_csv(io.BytesIO(z.read("reaction_metadata.csv")),keep_default_na=False)
        if roster.reaction_index.tolist()!=[q["reaction_index"] for q in rows] or roster.signature.tolist()!=[q["signature"] for q in rows]:raise ValueError("D10 roster mismatch")
        q=points[(points.mechanism==m)&(points.case_id==c)&(points.species=="CH3")];lo=q.z_m.astype(float).min();hi=q.z_m.astype(float).max();case=cases[c]
        for scope,l,h in (("original_domain",case["z_m"][0],case["z_m"][-1]),("measured_CH3_window",lo,hi)):
            f,e=[budget_array(v,rows,l,h) for v in raw];gross=max(e[:,3].sum(),1e-30)
            archived=budgets[(budgets.mechanism==m)&(budgets.case_id==c)&(budgets.scope==scope)].set_index("reaction_index")
            expected=archived.loc[roster.reaction_index,["production_kmol_m2_s","destruction_kmol_m2_s","net_kmol_m2_s"]].to_numpy(dtype=float)
            np.testing.assert_allclose(e[:,:3],expected,atol=1e-15,rtol=1e-10)
            for k,i in ix.items():
                if not i:
                    out.append(dict(mechanism=m,case_id=c,scope=scope,family=k,present=False,reaction_count=0));continue
                a,b=f[i].sum(axis=0),e[i].sum(axis=0);change=np.max(abs(a[:3]-b[:3]))/max(a[3],b[3],1e-30)
                out.append(dict(mechanism=m,case_id=c,scope=scope,family=k,present=True,reaction_count=len(i),production=b[0],destruction=b[1],net=b[2],absolute_activity=b[3],activity_share_pct=100*b[3]/gross,net_over_total_activity_pct=100*b[2]/gross,grid_change=change))
    output.mkdir(parents=True,exist_ok=True);p=output/"baseline_family_budget.csv";pd.DataFrame(out).to_csv(p,index=False)
    (output/"provenance.json").write_text(json.dumps(dict(status="prior_native_baseline_only",d10_run=50398278021,d10_archive_sha256=sha(d10archive),d10_provenance_sha256=sha(d10prior/"provenance.json"),d18_registry_sha256=sha(registry),raw_zip_pins=pins,table_sha256=sha(p),scope="No D18 perturbation solutions"),indent=2)+"\n")
    print(f"{len(out)} rows; {len(pins)} verified D10 raw ZIPs")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","d16prior","d17prior","d10archive","d7archive","d16raw","d10prior","d10zip","output"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
