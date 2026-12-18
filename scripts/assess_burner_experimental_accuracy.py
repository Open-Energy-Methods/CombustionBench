"""D9: source-matched experimental accuracy, distinct from numerical admissibility."""
import argparse,hashlib,io,json,math,sys,zipfile
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from scripts.aggregate_burner_multimechanism_continuation import (
    LABELS,ANCHOR,TARGETS,read_csv,digest,source_identity,validate_slot,subset
)
# Gerasimov Table 2 values previously transcribed in D3; not confidence intervals.
BANDS={**dict.fromkeys(("H2","CH4","H2O","CO","O2","CO2"),.20),
       **dict.fromkeys(("H","CH3","OH","C2H2","C2H4","CH2O","C2H6","HO2","H2O2"),.50),"AR":.10}
MAJOR={"H2","CH4","H2O","CO","O2","CO2"}
CASES=(ANCHOR,*TARGETS)

def load_inputs(dataset,archive,registry):
    reg=json.loads(registry.read_text());src=json.loads((dataset/"manifest.json").read_text())
    if reg["protocol"]!="D9_strict_original_accuracy_v1" or source_identity(src)!=reg["source"] or digest(dataset/src["raw_file"])!=src["raw_sha256"]:raise ValueError("Pinned source mismatch")
    for n,h in src["normalized_sha256"].items():
        if digest(dataset/n)!=h:raise ValueError("Source checksum mismatch: "+n)
    if digest(archive)!=reg["source_archive_sha256"]:raise ValueError("D7 exact ZIP mismatch")
    with zipfile.ZipFile(archive) as z:
        if set(z.namelist())!=set(reg["source_artifact_members_sha256"]):raise ValueError("Archive member roster mismatch")
        for n,h in reg["source_artifact_members_sha256"].items():
            if hashlib.sha256(z.read(n)).hexdigest()!=h:raise ValueError("Archive member checksum mismatch: "+n)
        status,profiles,points,reported=[read_csv(io.BytesIO(z.read(n+".csv"))) for n in ("status","profile_metrics","matched_points","five_way_strict_case_metrics")]
    source=read_csv(dataset/"species.csv");cases=read_csv(dataset/"cases.csv")
    observed=set(zip(status.mechanism,status.case_id))
    if len(status)!=reg["expected_slots"] or observed!={(l,c) for l in LABELS for c in CASES}:raise ValueError("Original case roster mismatch")
    if (status.status=="pass").sum()!=reg["expected_accepted"] or (status.status=="numerical_gate_failed").sum()!=reg["expected_rejected"]:raise ValueError("Original status mismatch")
    for case in CASES:
        s=source[source.case_id==case]
        for label in LABELS:validate_slot(subset(status,label,case),subset(profiles,label,case),subset(points,label,case),s)
    return reg,status,profiles,points,reported,source,cases

def profile_score(z,m,y,band):
    z,m,y=map(lambda a:np.asarray(a,dtype=float),(z,m,y))
    if not len(m) or not (z.shape==m.shape==y.shape) or not np.isfinite(np.r_[z,m,y]).all() or np.any(m<0):raise ValueError("Invalid measured/predicted profile")
    peak=float(m.max())
    if peak<=1e-12:raise ValueError("Measured peak too small for normalized score")
    e=y-m;rmse=float(np.sqrt(np.mean(e**2)))
    return dict(n=len(m),measured_peak_X=peak,rmse_X=rmse,mae_X=float(np.mean(abs(e))),bias_X=float(np.mean(e)),
                peak_normalized_rmse=rmse/peak,peak_normalized_mae=float(np.mean(abs(e)))/peak,
                peak_normalized_bias=float(np.mean(e))/peak,max_abs_error_over_measured_peak=float(np.max(abs(e)))/peak,
                sampled_peak_HAB_error_mm=float((z[np.argmax(y)]-z[np.argmax(m)])*1000),
                fraction_within_reported_accuracy_band=float(np.mean(abs(e)<=band*peak)),
                reported_accuracy_fraction_of_peak=band)

def cohorts(status,profiles):
    strict=[];excluded=[]
    for case in CASES:
        c=status[status.case_id==case]
        if set(c.mechanism)!=set(LABELS) or len(c)!=5:raise ValueError("Five-way case roster mismatch")
        case_pass=set(c.status)=={"pass"}
        p=profiles[profiles.case_id==case]
        for name in sorted(set(p.species)):
            t=p[p.species==name]
            all_pass=set(t[t.status=="pass"].mechanism)==set(LABELS)
            if case_pass and all_pass:strict.append((case,name))
            else:excluded.append(dict(case_id=case,species=name,all_case_gates_pass=case_pass,passing_profiles=sum(t.status=="pass"),unsupported_profiles=sum(t.status=="unsupported_species"),reason="case_gate" if not case_pass else "profile_gate_or_unsupported"))
    return strict,excluded

def strict_scores(status,profiles,points,source,cases):
    keys,excluded=cohorts(status,profiles);rows=[];aligned={}
    cm=cases.set_index("case_id")
    for case,name in keys:
        s=source[(source.case_id==case)&(source.species==name)].copy()
        s=s.assign(z=s.hab_mm.astype(float)/1000).sort_values(["z","source_locator"]).set_index("source_locator")
        z=s.z.to_numpy();m=s.mole_fraction.astype(float).to_numpy()
        condition=cm.loc[case]
        for label in LABELS:
            p=points[(points.case_id==case)&(points.species==name)&(points.mechanism==label)].set_index("source_locator")
            if not p.index.is_unique or set(p.index)!=set(s.index) or set(p.status)!={"pass"}:raise ValueError("Strict source-cell mismatch")
            p=p.loc[s.index]
            y=p.predicted_X.astype(float).to_numpy()
            if not np.allclose(p.measured_X.astype(float),m,atol=1e-18,rtol=1e-13) or not np.allclose(p.z_m.astype(float),z,atol=1e-18,rtol=1e-13):raise ValueError("Measurement identity mismatch")
            origin=set(p.origin_protocol)
            if len(origin)!=1:raise ValueError("Mixed source protocol")
            score=profile_score(z,m,y,BANDS[name])
            rows.append(dict(case_id=case,species=name,mechanism=label,pressure_atm=float(condition.pressure_atm),nominal_h2_pct=float(condition.nominal_h2_pct),nominal_phi=float(condition.nominal_phi),species_group="major" if name in MAJOR else "radical_or_intermediate",origin_protocol=next(iter(origin)),**score))
            aligned[case,name,label]=y
    return pd.DataFrame(rows),pd.DataFrame(excluded),aligned

def verify_strict(rows,reported,reg):
    key=["case_id","species","mechanism"];a=rows.set_index(key).sort_index();b=reported.set_index(key).sort_index()
    if not a.index.is_unique or not b.index.is_unique or not a.index.equals(b.index):raise ValueError("Strict profile roster differs from D7")
    for c in ("n","rmse_X","bias_X","peak_normalized_rmse"):
        if not np.allclose(a[c].astype(float),b[c].astype(float),rtol=1e-10,atol=1e-13):raise ValueError("Strict score differs from independently reproduced D7")
    if len(rows)!=5*reg["expected_strict_profiles"] or set(rows.case_id)!=set(reg["expected_strict_cases"]) or set(rows.groupby("mechanism").n.sum())!={reg["expected_strict_source_cells_per_mechanism"]}:raise ValueError("Unexpected cohort coverage")

def summaries(rows):
    def aggregate(keys):
        return rows.groupby(keys,sort=True).agg(profiles=("n","size"),source_cells=("n","sum"),mean_peak_nrmse=("peak_normalized_rmse","mean"),median_peak_nrmse=("peak_normalized_rmse","median"),mean_peak_bias=("peak_normalized_bias","mean"),mean_fraction_within_reported_band=("fraction_within_reported_accuracy_band","mean")).reset_index()
    all_=aggregate(["mechanism"])
    no_ch3=rows[rows.species!="CH3"].groupby("mechanism").peak_normalized_rmse.mean()
    all_["mean_peak_nrmse_without_CH3_sensitivity"]=all_.mechanism.map(no_ch3)
    return all_,aggregate(["mechanism","species"]),aggregate(["mechanism","case_id","pressure_atm","nominal_h2_pct","nominal_phi"]),aggregate(["mechanism","species_group"])

def paired(rows,aligned):
    ix=rows.set_index(["case_id","species","mechanism"]);out=[];creck=[]
    for case,name in sorted(set(zip(rows.case_id,rows.species))):
        for a,b in combinations(LABELS,2):
            aa=ix.loc[(case,name,a)];bb=ix.loc[(case,name,b)]
            e1=float(aa.peak_normalized_rmse);e2=float(bb.peak_normalized_rmse)
            out.append(dict(case_id=case,species=name,mechanism_a=a,mechanism_b=b,peak_nrmse_a=e1,peak_nrmse_b=e2,delta_b_minus_a=e2-e1))
        a,b="CRECK159_first","CRECK159_last";y=aligned[case,name,a];v=aligned[case,name,b]
        peak=float(ix.loc[(case,name,a)].measured_peak_X)
        creck.append(dict(case_id=case,species=name,n=len(y),max_prediction_change_over_simulated_peak=float(np.max(abs(y-v)))/max(float(np.max(abs(y))),float(np.max(abs(v))),1e-8),max_prediction_change_over_measured_peak=float(np.max(abs(y-v)))/peak,peak_nrmse_last_minus_first=float(ix.loc[(case,name,b)].peak_normalized_rmse-ix.loc[(case,name,a)].peak_normalized_rmse)))
    p=pd.DataFrame(out);p["a_lower"]=p.delta_b_minus_a>1e-10;p["b_lower"]=p.delta_b_minus_a< -1e-10
    summary=p.groupby(["mechanism_a","mechanism_b"],sort=True).agg(profiles=("species","size"),a_lower=("a_lower","sum"),b_lower=("b_lower","sum"),mean_delta_b_minus_a=("delta_b_minus_a","mean"),median_delta_b_minus_a=("delta_b_minus_a","median")).reset_index()
    summary["near_ties"]=summary.profiles-summary.a_lower-summary.b_lower
    return p,summary,pd.DataFrame(creck)

def condition_contrasts(rows):
    conditions=rows[["case_id","pressure_atm","nominal_h2_pct","nominal_phi"]].drop_duplicates()
    contrasts=[];design=[]
    for (_,a),(_,b) in combinations(conditions.iterrows(),2):
        changed=[k for k in ("pressure_atm","nominal_h2_pct","nominal_phi") if a[k]!=b[k]]
        design.append(dict(case_a=a.case_id,case_b=b.case_id,nominal_factors_changed=";".join(changed),one_nominal_factor=len(changed)==1))
        if len(changed)!=1:continue
        aa=rows[rows.case_id==a.case_id].set_index(["mechanism","species"])
        bb=rows[rows.case_id==b.case_id].set_index(["mechanism","species"])
        for k in aa.index.intersection(bb.index):
            contrasts.append(dict(case_a=a.case_id,case_b=b.case_id,nominal_factor=changed[0],mechanism=k[0],species=k[1],value_a=float(a[changed[0]]),value_b=float(b[changed[0]]),peak_nrmse_a=float(aa.loc[k].peak_normalized_rmse),peak_nrmse_b=float(bb.loc[k].peak_normalized_rmse),delta_b_minus_a=float(bb.loc[k].peak_normalized_rmse-aa.loc[k].peak_normalized_rmse)))
    return pd.DataFrame(design),pd.DataFrame(contrasts)

def run(dataset,archive,registry,output):
    reg,status,profiles,points,reported,source,cases=load_inputs(dataset,archive,registry)
    rows,excluded,aligned=strict_scores(status,profiles,points,source,cases);verify_strict(rows,reported,reg)
    macro,species,condition,groups=summaries(rows)
    pairs,pair_summary,creck=paired(rows,aligned);design,contrasts=condition_contrasts(rows)
    output.mkdir(parents=True,exist_ok=True)
    tabs={"strict_profile_scores":rows,"excluded_profiles":excluded,"mechanism_descriptive_summary":macro,"species_summary":species,"condition_summary":condition,"species_group_summary":groups,"paired_profile_differences":pairs,"pairwise_descriptive_summary":pair_summary,"creck_transport_policy_sensitivity":creck,"condition_design_audit":design,"one_nominal_factor_contrasts":contrasts}
    for n,t in tabs.items():t.to_csv(output/(n+".csv"),index=False,lineterminator="\n")
    stats=dict(accepted_original_slots=reg["expected_accepted"],rejected_original_slots=reg["expected_rejected"],strict_conditions=sorted(set(rows.case_id)),strict_species=sorted(set(rows.species)),strict_profiles_per_mechanism=len(rows)//5,strict_source_cells_per_mechanism=int(rows.groupby("mechanism").n.sum().iloc[0]),strict_prediction_rows=int(rows.n.sum()),creck_max_relative_prediction_difference=float(creck.max_prediction_change_over_simulated_peak.max()),creck_max_abs_peak_nrmse_delta=float(creck.peak_nrmse_last_minus_first.abs().max()),nominal_one_factor_contrasts=sorted(set(contrasts.nominal_factor)) if len(contrasts) else [],d8_effect="not pooled",no_global_ranking=True,source_archive_sha256=reg["source_archive_sha256"])
    (output/"summary.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(json.dumps(stats));return stats

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","archive","registry","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
