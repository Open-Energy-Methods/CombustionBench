"""Pinned source intake, independent experimental comparison, explicit failures."""
import sys,json,hashlib,platform,urllib.request,traceback
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.experimental_flame import SOURCE_REVISION,SOURCE_BLOB,SOURCE_BYTES,SOURCE_URL,SOURCE_DOC,REFERENCE_DOI,verify_source,read_gu_workbook,solve_case,errors
def main():
    out=ROOT/"results/experimental_flame";out.mkdir(parents=True,exist_ok=True)
    cache=ROOT/"data/experiments";cache.mkdir(parents=True,exist_ok=True)
    source=cache/"methaneflame_py.xlsx"
    meta=dict(source_url=SOURCE_URL,source_revision=SOURCE_REVISION,source_git_blob_sha1=SOURCE_BLOB,source_documentation=SOURCE_DOC,reference_doi=REFERENCE_DOI,source_sheet="gu00",selection="all 56 nonempty Gu et al. rows, no outcome-based exclusions",status="acquisition_started")
    def save(): (out/"manifest.json").write_text(json.dumps(meta,indent=2)+"\n")
    save()
    try:
        if source.exists():raw=source.read_bytes()
        else:
            with urllib.request.urlopen(SOURCE_URL,timeout=90) as response:raw=response.read(SOURCE_BYTES+1)
        meta["source_sha256"]=verify_source(raw);source.write_bytes(raw)
        rows=read_gu_workbook(source)
        # Preselect width checks by experimental conditions alone: min/max phi for each pressure.
        src=pd.DataFrame(rows)
        anchors=set()
        for _,q in src.groupby("pressure_atm"):
            ordered=q.sort_values(["phi","T_unburned_K","source_row"])
            anchors.update([int(ordered.iloc[0].source_row),int(ordered.iloc[-1].source_row)])
        meta.update(status="source_verified",observations=len(rows),domain_anchor_rows=sorted(anchors),pressure_atm=sorted(src.pressure_atm.unique().tolist()),T_K_range=[float(src.T_unburned_K.min()),float(src.T_unburned_K.max())],phi_range=[float(src.phi.min()),float(src.phi.max())])
        save()
        src.to_csv(out/"experimental_conditions.csv",index=False)
        results=[]
        for row in rows:
            anchor=row["source_row"] in anchors
            try:
                r=solve_case(row,expanded=anchor)
                passed=r["grid_gate"] and (not anchor or r["domain_gate"])
                rec=dict(**row,domain_check_requested=anchor,status="pass" if passed else "numerical_gate_failed",**r)
                rec["residual_m_s"]=rec["fine_speed_m_s"]-row["measured_speed_m_s"]
                rec["relative_error_pct"]=100*rec["residual_m_s"]/row["measured_speed_m_s"]
            except Exception as exc:
                rec=dict(**row,domain_check_requested=anchor,status="solver_failed",error_type=type(exc).__name__,error=str(exc))
                print(f"Case {row['experiment_id']} failed: {exc}",flush=True)
            results.append(rec)
            pd.DataFrame(results).to_csv(out/"predictions.csv",index=False)
            print(row["experiment_id"],rec["status"],rec.get("fine_speed_m_s"),flush=True)
        d=pd.DataFrame(results);passed=d[d.status=="pass"];metrics=[]
        if len(passed):
            for label,g in [("pooled",passed),*[ (f"{p:g} atm",q) for p,q in passed.groupby("pressure_atm") ],*[ (f"phi {p:g}",q) for p,q in passed.groupby("phi") ]]:
                metrics.append(dict(group=label,**errors(g.measured_speed_m_s,g.fine_speed_m_s)))
        pd.DataFrame(metrics).to_csv(out/"metrics.csv",index=False)
        gri=next((Path(x)/"gri30.yaml" for x in ct.get_data_directories() if (Path(x)/"gri30.yaml").is_file()),None)
        meta.update(status="completed" if len(passed)==len(rows) else "numerical_gate_failed",cantera=ct.__version__,python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,mechanism="gri30.yaml",mechanism_sha256=hashlib.sha256(gri.read_bytes()).hexdigest() if gri else None,transport="mixture-averaged",uncertainty_semantics="unresolved: retained raw, not used for weighting",n_pass=len(passed),n_failed=len(rows)-len(passed),metrics_scope="numerical-gate-passing rows only; incomplete run is not accepted",max_grid_refinement_delta=float(passed.grid_refinement_relative_delta.max()) if len(passed) else None)
        save();print(json.dumps(meta,indent=2));print(pd.DataFrame(metrics).to_string(index=False))
        if len(passed)!=len(rows):raise RuntimeError("Not all experimental cases passed numerical gates; partial metrics only")
    except Exception as exc:
        meta.update(error_type=type(exc).__name__,error=str(exc))
        if meta["status"]!="numerical_gate_failed":meta["status"]="blocked"
        save();raise
if __name__=="__main__":main()
