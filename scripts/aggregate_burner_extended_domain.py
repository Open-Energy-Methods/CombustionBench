"""Independent D8 replay of all numerical criteria from source-cell predictions."""
import argparse,hashlib,json,math,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.burner_extended_domain import evaluate,KEYS,OUTLET_CASE,REPLAY_LIMIT,LIMIT
from scripts.aggregate_burner_multimechanism_continuation import mechanism_identity,source_identity,read_csv,LABELS,digest

def inputs(dataset,registry,reference):
    reg=json.loads(registry.read_text());src=json.loads((dataset/"manifest.json").read_text())
    if reg["case_id"]!=OUTLET_CASE or reg["replay_tolerance"]!=REPLAY_LIMIT or reg["extended_threshold"]!=LIMIT:raise ValueError("Protocol registry mismatch")
    if source_identity(src)!=reg["source"] or digest(dataset/src["raw_file"])!=src["raw_sha256"]:raise ValueError("Source mismatch")
    for n,h in src["normalized_sha256"].items():
        if digest(dataset/n)!=h:raise ValueError("Normalized source mismatch")
    if digest(reference)!=reg["original_reference_sha256"]:raise ValueError("Original reference checksum mismatch")
    s=read_csv(dataset/"species.csv");s=s[s.case_id==OUTLET_CASE].copy()
    b=read_csv(reference)
    if set(b.mechanism)!=set(LABELS):raise ValueError("Missing original mechanisms")
    for label in LABELS:
        p=b[b.mechanism==label]
        if p.source_locator.duplicated().any() or set(p.source_locator)!=set(s.source_locator):raise ValueError("Original reference cells mismatch")
    return reg,src,s,b

def manifest_identity(manifest,reg,label):
    want=dict(mechanism=label,case_id=OUTLET_CASE,protocol="D8_extended_domain_v1",cantera=reg["cantera"],
              original_reference_sha256=reg["original_reference_sha256"],**reg["solver_hashes"],
              solver_sha256=digest(ROOT/"combustion_bench/burner_extended_domain.py"))
    for k,v in want.items():
        if manifest.get(k)!=v:raise ValueError("D8 manifest mismatch: "+k)
    if source_identity(manifest["source"])!=reg["source"] or mechanism_identity(manifest)!=reg["mechanisms"][label]:raise ValueError("D8 provenance mismatch")
    if manifest["preflight"]["converted_sha256"]!=manifest["mechanism_sha256"]:raise ValueError("Converted hash mismatch")

def audit(raw,source,baseline,label):
    if len(raw)!=len(source)*len(KEYS) or set(raw.mechanism)!={label} or set(raw.case_id)!={OUTLET_CASE}:raise ValueError("Raw ladder roster mismatch")
    if len(baseline)!=len(source) or set(baseline.source_locator)!=set(source.source_locator):raise ValueError("Original source roster mismatch")
    raw=raw.copy()
    for k in ("domain_factor","terminal_offset_K","grid_level"):raw[k]=raw[k].astype(float)
    if set(zip(raw.domain_factor,raw.terminal_offset_K,raw.grid_level))!=set(KEYS):raise ValueError("Incomplete configuration roster")
    s=source.set_index("source_locator");b=baseline.set_index("source_locator")
    if not s.index.is_unique or not b.index.is_unique:raise ValueError("Duplicate source cells")
    for key in KEYS:
        p=raw[(raw.domain_factor==key[0])&(raw.terminal_offset_K==key[1])&(raw.grid_level==key[2])].set_index("source_locator")
        if not p.index.is_unique or set(p.index)!=set(s.index):raise ValueError("Missing or duplicate measurement cell")
        p=p.loc[s.index]
        if not p.species.equals(s.species) or not b.loc[s.index].species.equals(s.species):raise ValueError("Species mismatch")
        for col,v in (("z_m",s.hab_mm.astype(float)/1000),("measured_X",s.mole_fraction.astype(float))):
            if not np.allclose(p[col].astype(float),v,rtol=1e-13,atol=1e-18):raise ValueError("Source coordinate/value mismatch")
    rows=[]
    for name in sorted(set(source.species)):
        ss=s[s.species==name].copy();ss=ss.assign(z=ss.hab_mm.astype(float)/1000).sort_values("z")
        bb=b.loc[ss.index];pp=raw[raw.species==name];states=set(bb.status)
        if len(states)!=1:raise ValueError("Inconsistent original profile status")
        state=next(iter(states));meta=dict(mechanism=label,case_id=OUTLET_CASE,species=name,n=len(ss))
        if state=="unsupported_species":
            if any(str(x)!="" for x in pp.predicted_X):raise ValueError("Unsupported species predicted")
            rows.append(dict(**meta,status=state,original_status=state));continue
        if state not in ("pass","numerical_gate_failed"):raise ValueError("Unexpected baseline status")
        if any(str(x)=="" for x in pp.predicted_X):raise ValueError("Supported species missing prediction")
        arrays={}
        for f,t,g in KEYS:
            p=pp[(pp.domain_factor==f)&(pp.terminal_offset_K==t)&(pp.grid_level==g)].set_index("source_locator")
            arrays[f,t,g]=p.loc[ss.index].predicted_X.astype(float).to_numpy()
        old={f:bb[col].astype(float).to_numpy() for f,col in ((1.,"predicted_X"),(1.25,"extended_125_X"),(1.5,"extended_150_X"))}
        rows.append(dict(**meta,**evaluate(ss.z.to_numpy(),ss.mole_fraction.astype(float).to_numpy(),arrays,old,state)))
    accepted=all(r["status"] in ("extended_pass","unsupported_species") for r in rows) and any(r["species"]=="CO" and r["status"]=="extended_pass" for r in rows)
    return dict(mechanism=label,case_id=OUTLET_CASE,original_case_status="numerical_gate_failed",status="extended_pass" if accepted else "extended_gate_failed"),rows

def run(dataset,registry,reference,isolated,output):
    reg,_,source,baseline=inputs(dataset,registry,reference)
    statuses=[];rows=[]
    for label in LABELS:
        folder=isolated/label
        try:
            m=json.loads((folder/"manifest.json").read_text());manifest_identity(m,reg,label)
            raw=read_csv(folder/"raw_ladder.csv")
            status,scores=audit(raw,source,baseline[baseline.mechanism==label],label)
            if m["status"]!=status["status"]:raise ValueError("Case status mismatch")
            expected=read_csv(folder/"profile_metrics.csv")
            if set(expected.species)!=set(r["species"] for r in scores) or expected.species.duplicated().any():raise ValueError("Reported profile roster mismatch")
            by=expected.set_index("species")
            for r in scores:
                for k,v in r.items():
                    actual=by.loc[r["species"],k]
                    if v is None:
                        if actual!="":raise ValueError("Reported metric differs")
                    elif isinstance(v,bool):
                        if str(v).lower()!=str(actual).lower():raise ValueError("Reported gate differs")
                    elif isinstance(v,(float,int)):
                        if not math.isclose(float(actual),v,rel_tol=1e-10,abs_tol=1e-13):raise ValueError("Reported metric differs")
                    elif str(v)!=str(actual):raise ValueError("Reported status differs")
            statuses.append(status);rows.extend(scores)
        except (OSError,ValueError,KeyError,TypeError,AttributeError) as e:
            statuses.append(dict(mechanism=label,case_id=OUTLET_CASE,original_case_status="numerical_gate_failed",status="missing_or_inadmissible_evidence",reason=str(e)))
    strict=all(r["status"]=="extended_pass" for r in statuses)
    matched=[]
    for name in sorted(set(source.species)):
        p=[r for r in rows if r["species"]==name and r["status"]=="extended_pass"]
        if set(r["mechanism"] for r in p)==set(LABELS):
            matched.extend(dict(**r,strict_case=strict) for r in p)
    output.mkdir(parents=True,exist_ok=True)
    for n,r in (("status",statuses),("profile_metrics",rows),("five_way_extended_profiles",matched),("five_way_strict_case_profiles",matched if strict else [])):
        pd.DataFrame(r).to_csv(output/(n+".csv"),index=False)
    summary=dict(expected_mechanisms=5,original_case_rejections=5,extended_case_passes=sum(r["status"]=="extended_pass" for r in statuses),extended_case_failures=sum(r["status"]=="extended_gate_failed" for r in statuses),missing_or_inadmissible=sum(r["status"]=="missing_or_inadmissible_evidence" for r in statuses),matched_profiles=len(matched)//5,strict_five_way_case=strict)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","registry","reference","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
