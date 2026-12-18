"""Fail closed on provenance, source cells and numerical gates; no unmatched rankings."""
import argparse, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
ANCHOR="G2023_P1_H25_PHI08"
TARGETS=("G2023_P1_H75_PHI12","G2023_P3_H50_PHI08","G2023_P3_H50_PHI12","G2023_P5_H75_PHI08","G2023_P5_H25_PHI12")
LABELS=("GRI30","RMech1","RMech2","CRECK159_first","CRECK159_last")
PASS_STATES={"pass","numerical_gate_failed"}
LIMIT=.03

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def mechanism_identity(m):
    label=m["mechanism"];p=m["preflight"]
    if label=="GRI30":return {"mechanism_sha256":m["mechanism_sha256"]}
    keys=("source_sha256","selected_transport_sha256","n_species","n_reactions","cantera","status") if label.startswith("RMech") else ("policy","revision","transport_sha256","selected_table_sha256","n_species","n_reactions","cantera","status")
    out={k:p[k] for k in keys}
    if label.startswith("CRECK"):out["source_files"]=p["original_source"]["source_files"]
    return out

def source_identity(m):return {k:m[k] for k in ("raw_sha256","normalized_sha256")}

def validate_manifest(m,label,case,reg):
    expected={"mechanism":label,"case_id":case,"protocol":"D7_full_rate_condition_continuation","anchor_case_id":ANCHOR,
              "cantera":reg["cantera"],**reg["solver_hashes"]}
    expected["solver_sha256"]=digest(ROOT/"combustion_bench/burner_multimechanism_continuation.py")
    for k,v in expected.items():
        if m.get(k)!=v:raise ValueError("Manifest mismatch: "+k)
    if source_identity(m["source"])!=reg["source"]:raise ValueError("Source mismatch")
    if mechanism_identity(m)!=reg["mechanisms"][label]:raise ValueError("Mechanism identity mismatch")
    if m["preflight"]["converted_sha256"]!=m["mechanism_sha256"]:raise ValueError("Converted chemistry checksum mismatch")

def read_csv(path):
    try:return pd.read_csv(path,float_precision="round_trip",keep_default_na=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()

def subset(d,label,case):
    return d[(d.mechanism==label)&(d.case_id==case)].copy() if len(d) else d.copy()

def validate_slot(status,profiles,points,source):
    if len(status)!=1:raise ValueError("Expected one status")
    state=status.iloc[0].status
    if state not in PASS_STATES:
        if len(profiles) or len(points):raise ValueError("Failed slot has accuracy data")
        return
    if not len(profiles) or not len(points):raise ValueError("Missing profiles")
    if profiles.species.duplicated().any() or set(profiles.species)!=set(source.species):raise ValueError("Profile roster mismatch")
    if points.source_locator.duplicated().any() or source.source_locator.duplicated().any() or set(points.source_locator)!=set(source.source_locator):raise ValueError("Source cell roster mismatch")
    p=points.set_index("source_locator").sort_index();s=source.set_index("source_locator").sort_index()
    if not p.species.equals(s.species):raise ValueError("Species mismatch")
    # CSV round-trip can change the final binary digit; scale-relative tolerance only.
    for observed,expected in [(p.z_m,s.hab_mm/1000),(p.measured_X,s.mole_fraction)]:
        if not np.allclose(observed.astype(float),expected.astype(float),atol=1e-18,rtol=1e-13):raise ValueError("Source value/coordinate mismatch")
    for r in profiles.itertuples():
        part=points[points.species==r.species]
        if int(r.n)!=len(part) or set(part.status)!={r.status}:raise ValueError("Profile status/count mismatch")
        if r.status=="unsupported_species":
            if any(str(v)!="" for v in part.predicted_X):raise ValueError("Unsupported species with predictions")
            continue
        if r.status not in PASS_STATES:raise ValueError("Unregistered profile status")
        cols=["fine_grid_100","fine_grid_125","fine_grid_150","outlet_100_125","outlet_125_150","outlet_100_150"]
        changes=[float(getattr(r,c)) for c in cols]
        if not all(math.isfinite(v) and v>=0 for v in changes):raise ValueError("Invalid numerical change")
        grid=max(changes[:3])<=LIMIT;outlet=max(changes[3:])<=LIMIT
        if str(r.grid_gate).lower()!=str(grid).lower() or str(r.outlet_gate).lower()!=str(outlet).lower() or (r.status=="pass")!=(grid and outlet):raise ValueError("Numerical status mismatch")
        for col in ("predicted_X","extended_125_X","extended_150_X"):
            v=part[col].astype(float)
            if not np.isfinite(v).all() or (v< -1e-10).any():raise ValueError("Invalid prediction")
    accepted=all(v in ("pass","unsupported_species") for v in profiles.status) and any((profiles.species=="CO")&(profiles.status=="pass"))
    if (state=="pass")!=accepted:raise ValueError("Case gate mismatch")

def matched_rows(status,profiles,points):
    rows=[];coverage=[]
    for case in (ANCHOR,*TARGETS):
        st=status[status.case_id==case];strict=len(st)==5 and set(st.status)=={"pass"}
        p=profiles[profiles.case_id==case]
        for species in sorted(set(p.species)):
            selected=p[p.species==species]
            good=set(selected[selected.status=="pass"].mechanism)
            complete=good==set(LABELS)
            coverage.append(dict(case_id=case,species=species,passing_mechanisms=len(good),five_way_profile=complete,five_way_case=strict and complete))
            if not complete:continue
            for label in LABELS:
                cells=points[(points.case_id==case)&(points.species==species)&(points.mechanism==label)]
                y=cells.predicted_X.astype(float).to_numpy();m=cells.measured_X.astype(float).to_numpy()
                e=y-m;peak=max(m)
                rows.append(dict(case_id=case,species=species,mechanism=label,n=len(m),rmse_X=float(np.sqrt(np.mean(e**2))),bias_X=float(np.mean(e)),peak_normalized_rmse=float(np.sqrt(np.mean(e**2))/peak) if peak>0 else None,strict_case=strict,origin_protocol=selected[selected.mechanism==label].iloc[0].origin_protocol))
    return rows,coverage

def run(dataset,baseline,isolated,output,registry):
    reg=json.loads(registry.read_text());src=json.loads((dataset/"manifest.json").read_text())
    if source_identity(src)!=reg["source"]:raise ValueError("Normalized dataset differs from baseline")
    for name,hash_ in src["normalized_sha256"].items():
        if digest(dataset/name)!=hash_:raise ValueError("Normalized source checksum mismatch")
    if digest(dataset/src["raw_file"])!=src["raw_sha256"]:raise ValueError("Raw source checksum mismatch")
    source=read_csv(dataset/"species.csv")
    archive={}
    for protocol,entry in reg["archives"].items():
        path=baseline/entry["filename"]
        if digest(path)!=entry["sha256"]:raise ValueError("Baseline archive checksum mismatch")
        with zipfile.ZipFile(path) as z:archive[protocol]=[read_csv(io.BytesIO(z.read(n+".csv"))) for n in ("status","profile_metrics","matched_points")]
    result=[[],[],[]]
    for case in (ANCHOR,*TARGETS):
        for label in LABELS:
            protocol="D5_anchor" if case==ANCHOR else "D6_GRI" if label=="GRI30" else "D7"
            try:
                if protocol!="D7":tables=[subset(t,label,case) for t in archive[protocol]]
                else:
                    folder=isolated/f"{label}__{case}";manifest=folder/"manifest.json"
                    if not manifest.exists():raise FileNotFoundError("No completed manifest")
                    m=json.loads(manifest.read_text())
                    # Input-blocked attempts remain coverage evidence, not accuracy evidence.
                    if m.get("status")=="input_blocked":
                        if (m.get("mechanism"),m.get("case_id"))!=(label,case):raise ValueError("Input-blocked identity mismatch")
                        tables=[pd.DataFrame([dict(mechanism=label,case_id=case,status="input_blocked")]),pd.DataFrame(),pd.DataFrame()]
                    else:
                        validate_manifest(m,label,case,reg)
                        tables=[read_csv(folder/(n+".csv")) for n in ("status","profile_metrics","matched_points")]
                        for t in tables:
                            if len(t) and (set(t.mechanism)!={label} or set(t.case_id)!={case}):raise ValueError("Slot identity mismatch")
                        if len(tables[0])!=1 or tables[0].iloc[0].status!=m["status"]:raise ValueError("Manifest status mismatch")
                validate_slot(*tables,source[source.case_id==case])
            except (ValueError,KeyError,FileNotFoundError,TypeError,AttributeError) as e:
                if protocol!="D7":raise
                tables=[pd.DataFrame([dict(mechanism=label,case_id=case,status="missing_or_inadmissible_evidence",error=str(e))]),pd.DataFrame(),pd.DataFrame()]
            for collection,t in zip(result,tables,strict=True):
                if len(t):collection.append(t.assign(origin_protocol=protocol))
    status,profiles,points=[pd.concat(t,ignore_index=True) for t in result]
    rows,coverage=matched_rows(status,profiles,points)
    output.mkdir(parents=True,exist_ok=True)
    for name,tab in (("status",status),("profile_metrics",profiles),("matched_points",points),("five_way_profile_metrics",pd.DataFrame(rows)),("five_way_strict_case_metrics",pd.DataFrame([r for r in rows if r["strict_case"]])),("five_way_coverage",pd.DataFrame(coverage))):
        tab.to_csv(output/(name+".csv"),index=False)
    summary=dict(expected_slots=30,status_counts={k:int(v) for k,v in status.status.value_counts().items()},matched_profiles=sum(r["five_way_profile"] for r in coverage),strict_matched_profiles=sum(r["five_way_case"] for r in coverage),strict_cases=sorted({r["case_id"] for r in coverage if r["five_way_case"]}),matched_source_cells_per_mechanism=sum(r["n"] for r in rows if r["mechanism"]=="GRI30"),no_global_ranking=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ("dataset","baseline","isolated","output","registry"):p.add_argument("--"+name,type=Path,required=True)
    run(**vars(p.parse_args()))
