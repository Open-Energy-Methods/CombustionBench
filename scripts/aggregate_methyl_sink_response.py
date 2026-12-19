"""Independent D18 reconstruction; exact pre-existing flame/source evidence and raw rates."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.methyl_sink_response import *
from scripts.aggregate_abstraction_response import report_state as old_report,predict
from scripts.aggregate_radical_pool_factorial import sha,unpack,mechanism_identity,source_identity
from combustion_bench.burner_profiles import load_dataset
from combustion_bench.abstraction_response import target_roster as old_targets

TABLES=("numerical","profiles","sampled_points","sensitivity","responses","family_budgets","baseline_reactions","fixed_native","presence")
def table(path,name):
    with zipfile.ZipFile(path) as z:return pd.read_csv(io.BytesIO(z.read(name+".csv")),float_precision="round_trip",keep_default_na=False)

def inputs(dataset,registry,d16prior,d17prior,d10archive,d7archive):
    reg=json.loads(registry.read_text());old=json.loads((ROOT/"data/benchmarks/d16_abstraction_response_identity.json").read_text())
    for k,v in dict(protocol=PROTOCOL,mechanisms=old["mechanisms"],cases=old["cases"],target_families=list(TARGETS),partition=list(PARTITION),log_steps=list(STEPS),grid_gate=GRID,rate_grid_gate=RATE_GRID,replay_gate=REPLAY,rate_replay_gate=RATE_REPLAY,source_closure_gate=RATE_CLOSURE_LIMIT,response_relative_gate=RESPONSE_REL,response_floor=RESPONSE_FLOOR,restore_relative_gate=RESTORE_REL,d16_run=50487865221,d17_run=50523445850).items():
        if reg[k]!=v:raise ValueError("D18 registration mismatch: "+k)
    for k,p in (("d16_archive",d16prior/"d16_aggregate_artifact.zip"),("d16_provenance",d16prior/"provenance.json"),("d16_registry",ROOT/"data/benchmarks/d16_abstraction_response_identity.json"),("d16_solver",ROOT/"combustion_bench/abstraction_response.py"),("d17_archive",d17prior/"d17_aggregate_artifact.zip"),("d17_provenance",d17prior/"provenance.json"),("d10_archive",d10archive),("d7_archive",d7archive)):
        if sha(p)!=reg[k+"_sha256"]:raise ValueError("D18 prior mismatch: "+k)
    pairs={f"{m}__{c}" for m in reg["mechanisms"] for c in reg["cases"]}
    if set(reg["baseline_members"])!=pairs or set(reg["targets"])!=set(reg["mechanisms"]):raise ValueError("Registered roster incomplete")
    for prior,tag,run in ((d16prior,"d16",reg["d16_run"]),(d17prior,"d17",reg["d17_run"])):
        prov=json.loads((prior/"provenance.json").read_text())
        if set(prov["artifacts"])!=pairs or prov["workflow_run"]!=run or not prov["independent_table_match"]:raise ValueError("Parent provenance incomplete")
        if tag=="d16" and prov["baseline_member_sha256"]!=reg["baseline_members"]:raise ValueError("Baseline member pins changed")
        archive=prior/(tag+"_aggregate_artifact.zip")
        with zipfile.ZipFile(archive) as z:summary=json.loads(z.read("summary.json"))
        status=table(archive,"status")
        if summary["passes"]!=25 or summary["missing_or_inadmissible"] or len(status)!=25 or set(zip(status.mechanism,status.case_id,status.status))!={(m,c,"pass") for m in reg["mechanisms"] for c in reg["cases"]}:raise ValueError("Parent incomplete")
    with zipfile.ZipFile(d10archive) as z:summary=json.loads(z.read("summary.json"))
    if summary["budget_passes"]!=25 or summary["missing_or_inadmissible"]:raise ValueError("D10 incomplete")
    points=table(d7archive,"matched_points");budgets=table(d10archive,"reaction_budget")
    prev=table(d16prior/"d16_aggregate_artifact.zip","profiles")
    source,cases=load_dataset(dataset)
    if source_identity(source)!=old["source"]:raise ValueError("Source identity mismatch")
    return reg,old,{c["case_id"]:c for c in cases},points,budgets,prev

def pinned(base,reg,old,label,cid):
    members=reg["baseline_members"][f"{label}__{cid}"]
    if {n:sha(base/n) for n in members}!=members:raise ValueError("D16 member mismatch")
    m=json.loads((base/"manifest.json").read_text())
    if (m["protocol"],m["mechanism"],m["case_id"],m["status"],m["n_reactions"],m["solver_sha256"],m["registry_sha256"])!=("D16_native_abstraction_response_v1",label,cid,"pass",old["reaction_counts"][label],reg["d16_solver_sha256"],reg["d16_registry_sha256"]):raise ValueError("D16 manifest mismatch")
    if old_targets(m["roster"])!=old["targets"][label] or partition(m["roster"])!=reg["targets"][label]:raise ValueError("Registered partition mismatch")
    return m,members

def manifest_check(m,prev,registry,members,label,cid):
    expected=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,d16_members=members,solver_sha256=sha(ROOT/"combustion_bench/methyl_sink_response.py"),registry_sha256=sha(registry),cantera=prev["cantera"],roster=prev["roster"],n_reactions=prev["n_reactions"],partition=partition(prev["roster"]))
    if any(m.get(k)!=v for k,v in expected.items()):raise ValueError("D18 manifest mismatch")
    new=m["identity"];old=prev["identity"]
    if new["mechanism"]!=label or mechanism_identity(new)!=mechanism_identity(old) or new["mechanism_sha256"]!=new["preflight"]["converted_sha256"]:raise ValueError("Native mechanism changed")

def audit(folder,base,case,m,reference,archived,prior_profiles):
    rows=m["roster"];by=partition(rows);stage_names=stages(by);targets=[k for k in TARGETS if by[k]];n=m["n_reactions"]
    lookup={r["reaction_index"]:j for j,r in enumerate(rows)};ix={k:[lookup[i] for i in v] for k,v in by.items()}
    result={k:[] for k in TABLES};states={};numeric=result["numerical"]
    for g in LEVELS:
        native=unpack(base/f"{g}__baseline.npz");old_report(native,native,case,old_targets(rows),n,"baseline")
        for stage in stage_names:
            raw=unpack(folder/f"{g}__{stage}.npz");diag=validate_state(raw,native,case,rows,n,stage);states[g,stage]=raw
            replay=max(relative_profile_change(a,b) for a,b in zip(native["X"],raw["X"],strict=True)) if stage=="baseline" else None
            if replay is not None and replay>REPLAY:raise ValueError("D16 native baseline replay")
            numeric.append(dict(grid=g,stage=stage,grid_points=len(raw["z"]),native_replay=replay,**diag))
    if len(states["extra","baseline"]["z"])<=len(states["fine","baseline"]["z"]):raise ValueError("Grid ladder invalid")
    c3=reference[reference.species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    for k in PARTITION:
        result["presence"].append(dict(family=k,present=bool(by[k]),intervened=k in targets,reaction_count=len(by[k]),reaction_indices=json.dumps(by[k]),rate_types=json.dumps(sorted({rows[j]["rate_type"] for j in ix[k]})),third_body_count=sum(bool(rows[j]["third_body"]) for j in ix[k])))
    for scope,l,h in (("original_domain",case["z_m"][0],case["z_m"][-1]),("measured_CH3_window",lo,hi)):
        arr={key:budget_array(raw,rows,l,h) for key,raw in states.items()}
        old=archived[archived.scope==scope].set_index("reaction_index")
        ids=list(lookup)
        if old.index.duplicated().any() or set(old.index)!=set(ids):raise ValueError("D10 reaction coverage mismatch")
        if old.loc[ids,"signature"].tolist()!=[q["signature"] for q in rows]:raise ValueError("D10 signature mismatch")
        expect=old.loc[ids,["production_kmol_m2_s","destruction_kmol_m2_s","net_kmol_m2_s"]].to_numpy(dtype=float)
        b=arr["extra","baseline"];gross=max(float(b[:,3].sum()),1e-30)
        err=float(np.max(abs(b[:,:3]-expect))/gross)
        if err>RATE_REPLAY:raise ValueError("D10 full reaction replay gate")
        for j,q in enumerate(rows):
            result["baseline_reactions"].append(dict(scope=scope,family=family(q),**q,production=b[j,0],destruction=b[j,1],net=b[j,2],absolute_activity=b[j,3],activity_share=b[j,3]/gross,archive_error_over_total=float(np.max(abs(b[j,:3]-expect[j]))/gross)))
        for stage in stage_names:
            f,e=[arr[g,stage] for g in LEVELS]
            for k,ii in list(ix.items())+[("all_CH3",list(range(len(rows))))]:
                if not ii:continue
                q,t=f[ii].sum(axis=0),e[ii].sum(axis=0);baseval=b[ii].sum(axis=0)
                den=max(q[3],t[3],1e-30);grid=float(np.max(abs(q[:3]-t[:3]))/den)
                required=k in targets or k=="all_CH3"
                result["family_budgets"].append(dict(scope=scope,stage=stage,family=k,production=t[0],destruction=t[1],net=t[2],absolute_activity=t[3],activity_share=t[3]/max(float(e[:,3].sum()),1e-30),grid_change=grid,grid_gate_required=required,grid_pass=grid<=RATE_GRID,baseline_replay=err if stage=="baseline" else None))
            if stage!="baseline" and not stage.endswith("restored"):
                k=stage.split("__")[0];_,step=stage_info(stage,by)
                net0=float(b[:,2].sum());frozen=net0+(np.exp(step)-1.)*float(b[ix[k],2].sum());actual=float(e[:,2].sum())
                result["fixed_native"].append(dict(scope=scope,stage=stage,family=k,log_factor=step,base_net=net0,fixed_state_net=frozen,native_net=actual,baseline_absolute_activity=gross,fixed_delta_over_gross=(frozen-net0)/gross,native_delta_over_gross=(actual-net0)/gross,relaxation_delta_over_gross=(actual-frozen)/gross))
    names=states["extra","baseline"]["species"].tolist()
    max_replay=0.
    for name in sorted(set(reference.species)):
        r=reference[reference.species==name].sort_values("source_locator")
        if name not in names:
            if set(r.status)!={"unsupported_species"}:raise ValueError("Species support changed")
            continue
        if set(r.status)!={"pass"} or r.source_locator.duplicated().any():raise ValueError("Source cells invalid")
        z=r.z_m.astype(float).to_numpy();measured=r.measured_X.astype(float).to_numpy();orig=r.predicted_X.astype(float).to_numpy()
        values={key:predict(raw,name,z) for key,raw in states.items()};baseline=values["extra","baseline"];scale=max(float(np.max(abs(baseline))),1e-8)
        replay=relative_profile_change(orig,baseline)
        if replay>REPLAY:raise ValueError("D7/D9 source replay")
        p=prior_profiles[(prior_profiles.species==name)&(prior_profiles.stage=="baseline")]
        if len(p)!=1:raise ValueError("D16 profile coverage")
        cur=profile_metrics(measured,baseline,baseline);replay16=max(abs(cur[k]-float(p.iloc[0][k]))/(1. if k=="nrmse" else scale) for k in ("nrmse","predicted_peak_X","bias_X"))
        max_replay=max(max_replay,replay16)
        if replay16>REPLAY:raise ValueError("D16 source cell replay")
        for stage in stage_names:
            f,e=[values[g,stage] for g in LEVELS];grid=relative_profile_change(f,e);metrics=profile_metrics(measured,baseline,e)
            if name=="CH3":metrics.update(native_metrics(states["extra",stage],name,lo,hi))
            result["profiles"].append(dict(species=name,stage=stage,n=len(z),grid_change=grid,grid_pass=grid<=GRID,baseline_replay=replay,d16_metric_replay=replay16,**metrics))
            for i,loc in enumerate(r.source_locator):result["sampled_points"].append(dict(species=name,stage=stage,source_locator=loc,z_m=float(z[i]),measured_X=float(measured[i]),fine_X=float(f[i]),extra_X=float(e[i])))
        for k in targets:
            slopes={(g,h):central(values[g,f"{k}__plus_{suffix}"],values[g,f"{k}__minus_{suffix}"],h,scale) for g in LEVELS for h,suffix in zip(STEPS,("05","10"),strict=True)}
            rest=max(float(np.max(abs(values[g,f"{k}__{side}_restored"]-values[g,"baseline"]))/scale) for g in LEVELS for _,side in BRANCHES)
            diag=response_diagnosis(slopes["fine",.05],slopes["extra",.05],slopes["extra",.10],rest);sens=slopes["extra",.05];idx=int(np.argmax(abs(sens)))
            result["sensitivity"].append(dict(species=name,family=k,baseline_scale_X=scale,max_signed_derivative=float(sens[idx]),max_derivative_z_m=float(z[idx]),restoration_change=rest,**diag))
            for metric in ("nrmse","sampled_peak_X","window_peak_X","window_integral_X_m"):
                if metric in ("window_peak_X","window_integral_X_m") and name!="CH3":continue
                if metric=="nrmse":vals={key:float(np.sqrt(np.mean((v-measured)**2))/max(measured.max(),1e-12)) for key,v in values.items()};norm=1.
                elif metric=="sampled_peak_X":vals={key:float(v.max()) for key,v in values.items()};norm=scale
                else:vals={key:native_metrics(raw,name,lo,hi)[metric] for key,raw in states.items()};norm=max(abs(vals["extra","baseline"]),1e-30)
                d={(g,h):float(central(vals[g,f"{k}__plus_{suffix}"],vals[g,f"{k}__minus_{suffix}"],h,norm)) for g in LEVELS for h,suffix in zip(STEPS,("05","10"),strict=True)}
                noise=max(abs(vals[g,f"{k}__{side}_restored"]-vals[g,"baseline"])/norm for g in LEVELS for _,side in BRANCHES)
                result["responses"].append(dict(species=name,family=k,metric=metric,normalization=norm,baseline=vals["extra","baseline"],derivative=d["extra",.05],fine_derivative=d["fine",.05],wide_derivative=d["extra",.10],**response_diagnosis(d["fine",.05],d["extra",.05],d["extra",.10],noise)))
    if not any(r["species"]=="CH3" for r in result["sensitivity"]):raise ValueError("CH3 response missing")
    j=names.index("CH3");native_rest=max(relative_profile_change(states[g,"baseline"]["X"][j],states[g,f"{k}__{side}_restored"]["X"][j]) for g in LEVELS for k in targets for _,side in BRANCHES)
    gates=dict(profile_grid_pass=all(r["grid_pass"] for r in result["profiles"]),rate_grid_pass=all(r["grid_pass"] for r in result["family_budgets"] if r["grid_gate_required"]),restoration_pass=native_rest<=REPLAY and max(r["restoration_change"] for r in result["sensitivity"])<=REPLAY,max_native_CH3_restoration=native_rest,max_d16_metric_replay=max_replay,max_source_closure=max(q["source_closure"] for q in numeric))
    return gates,result

def run(dataset,registry,d16prior,d17prior,d10archive,d7archive,d16raw,isolated,output):
    reg,old,cases,points,budgets,prior=inputs(dataset,registry,d16prior,d17prior,d10archive,d7archive)
    status=[];allrows={k:[] for k in TABLES}
    for label in reg["mechanisms"]:
      for cid in reg["cases"]:
        ident=dict(mechanism=label,case_id=cid);slot=f"{label}__{cid}";folder=isolated/slot;base=d16raw/slot
        try:
            prev,members=pinned(base,reg,old,label,cid)
            m=json.loads((folder/"manifest.json").read_text());manifest_check(m,prev,registry,members,label,cid)
            where=lambda df:df[(df.mechanism==label)&(df.case_id==cid)]
            gates,result=audit(folder,base,cases[cid],m,where(points),where(budgets),where(prior))
            accepted=all(gates[k] for k in ("profile_grid_pass","rate_grid_pass","restoration_pass"));wanted="pass" if accepted else "numerical_gate_failed"
            if m["status"]!=wanted:raise ValueError("Status mismatch")
            for k,rr in result.items():
                reported=pd.read_csv(folder/(k+".csv"),float_precision="round_trip")
                # Use typed numeric NaNs; round-trip text and optional fields consistently.
                expected=pd.read_csv(io.StringIO(pd.DataFrame(rr).to_csv(index=False)),float_precision="round_trip")
                pd.testing.assert_frame_equal(reported,expected,check_exact=False,rtol=1e-10,atol=1e-15,check_dtype=False)
                allrows[k].extend(dict(**ident,accepted=accepted,**r) for r in rr)
            status.append(dict(**ident,status=wanted,**gates))
        except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,AssertionError) as e:
            status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for k,rr in dict(status=status,**allrows).items():pd.DataFrame(rr).to_csv(output/(k+".csv"),index=False)
    summary=dict(expected_slots=25,passes=sum(q["status"]=="pass" for q in status),numerical_gate_failures=sum(q["status"]=="numerical_gate_failed" for q in status),missing_or_inadmissible=sum(q["status"]=="missing_or_inadmissible" for q in status),planned_states=sum(len(stages(v)) for v in reg["targets"].values())*len(reg["cases"])*len(LEVELS),absent_target_slots=sum(not v[k] for v in reg["targets"].values() for k in TARGETS)*len(reg["cases"]),baseline_mechanisms_unchanged=True,no_rate_fitting=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("dataset","registry","d16prior","d17prior","d10archive","d7archive","d16raw","isolated","output"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
