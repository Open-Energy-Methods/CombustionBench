"""Audit D12 paired native states, equal-state source evaluations and decomposition."""
import argparse,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from combustion_bench.common_state_ch3 import (PROTOCOL,EVALS,SCOPES,LEVELS,REPLAY,NATIVE_BUDGET_REPLAY,GRID_GATE,CLOSURE,PROJECTION_ATTENTION,aligned,diagnostic_rows)
from combustion_bench.burner_profiles import relative_profile_change
from scripts.aggregate_c2_pathway_ablation import load_inputs as d11_inputs
from scripts.aggregate_ch3_kinetic_diagnosis import manifest_identity as d10_manifest,read_csv,compare_reported,digest,LABELS

def load_inputs(dataset,archive,d9reg,d10reg,d10archive,d11reg,d11archive,d11provenance,registry):
    reg=json.loads(registry.read_text())
    if (reg["protocol"],reg["replay_gate"],reg["native_budget_replay_gate"],reg["decomposition_grid_gate"],reg["closure_gate"],reg["projection_attention"])!=(PROTOCOL,REPLAY,NATIVE_BUDGET_REPLAY,GRID_GATE,CLOSURE,PROJECTION_ATTENTION):raise ValueError("D12 registration mismatch")
    for p,k in ((d11archive,"d11_archive_sha256"),(d11provenance,"d11_provenance_sha256"),(d11reg,"d11_registry_sha256"),(ROOT/"combustion_bench/c2_pathway_ablation.py","d11_solver_sha256")):
        if digest(p)!=reg[k]:raise ValueError("Pinned D11 evidence/solver mismatch")
    prior,d10,points,_,cases=d11_inputs(dataset,archive,d9reg,d10reg,d10archive,d11reg)
    if reg["cases"]!=prior["cases"] or reg["reduced"]!="RMech2" or set(reg["donors"])!=set(LABELS)-{"RMech2"}:raise ValueError("Unregistered pair roster")
    with zipfile.ZipFile(d11archive) as z:
        summary=json.loads(z.read("summary.json"));status=read_csv(io.BytesIO(z.read("status.csv")))
    if any(summary[k]!=v for k,v in dict(expected_intervention_slots=20,structural_controls=5,passes=20,numerical_gate_failures=0,missing_or_inadmissible=0,baseline_mechanisms_unchanged=True).items()):raise ValueError("D11 incomplete")
    want={(m,c,"structural_control_no_target" if m=="RMech2" else "pass") for m in LABELS for c in reg["cases"]}
    if len(status)!=25 or set(zip(status.mechanism,status.case_id,status.status))!=want:raise ValueError("D11 status roster mismatch")
    provenance=json.loads(d11provenance.read_text())
    if set(provenance["baseline_member_sha256"])!={f"{m}__{c}" for m in reg["donors"] for c in reg["cases"]}:raise ValueError("D11 baseline roster mismatch")
    with zipfile.ZipFile(d10archive) as z:
        reactions=read_csv(io.BytesIO(z.read("reaction_budget.csv")))
        budgets=read_csv(io.BytesIO(z.read("budget_summary.csv")))
    return reg,prior,d10,points,cases,provenance,reactions,budgets

def manifest_identity(m,reg,d10,label,cid):
    want=dict(protocol=PROTOCOL,mechanism=label,case_id=cid,reduced=reg["reduced"],d11_archive_sha256=reg["d11_archive_sha256"],d11_provenance_sha256=reg["d11_provenance_sha256"],solver_sha256=digest(ROOT/"combustion_bench/common_state_ch3.py"))
    for k,v in want.items():
        if m.get(k)!=v:raise ValueError("D12 manifest mismatch: "+k)
    for name,key in ((label,"donor_identity"),(reg["reduced"],"reduced_identity")):d10_manifest(m[key],d10,name,cid)
    if m["donor_source"] not in ("pinned_D11_baseline","fresh_original_replay"):raise ValueError("Unregistered donor source")

def roster(rows):
    return sorted((int(r["reaction_index"]),str(r["signature"]),str(r["equation"]),float(r["reactant_CH3"]),float(r["product_CH3"])) for r in rows)

def expected_roster(reactions,label,cid):
    r=reactions[(reactions.mechanism==label)&(reactions.case_id==cid)&(reactions.scope=="original_domain")]
    entries=roster(r.to_dict("records"))
    if not entries or len(entries)!=len({x[0] for x in entries}):raise ValueError("Invalid D10 native roster")
    return entries

def source_replay(raw,reference):
    names=raw["species"].tolist();changes=[]
    for name,group in reference.groupby("species"):
        status=set(group.status)
        if name not in names:
            if status!={"unsupported_species"}:raise ValueError("Changed source support")
            continue
        if status!={"pass"}:raise ValueError("Changed source support")
        z=group.z_m.astype(float).to_numpy()
        if np.min(z)<raw["z"][0] or np.max(z)>raw["z"][-1]:raise ValueError("Outside native source domain")
        pred=np.interp(z,raw["z"],raw["X"][names.index(name)])
        changes.append(relative_profile_change(group.predicted_X.astype(float).to_numpy(),pred))
    if not changes or max(changes)>REPLAY:raise ValueError("D10 sampled native replay failed")
    return max(changes)

def unpack(raw,prefix):
    return {k:raw[prefix+"_"+k] for k in ("z","T","X","species")}

def native_replay(values,keys,reactions,label,cid,scope):
    q=reactions[(reactions.mechanism==label)&(reactions.case_id==cid)&(reactions.scope==scope)]
    cols=("production_kmol_m2_s","destruction_kmol_m2_s","net_kmol_m2_s")
    grouped=q.assign(**{k:q[k].astype(float) for k in cols}).groupby("signature")[list(cols)].sum()
    ref=grouped.reindex(keys,fill_value=0.).to_numpy().T
    scale=max(float(np.max(abs(ref[:2].sum(axis=-1)))),1e-30)
    return max(float(np.max(abs(values-ref))),float(np.max(abs(values.sum(axis=-1)-ref.sum(axis=-1)))))/scale

def audit_case(folder,m,reg,case,points,reactions):
    label=m["mechanism"];cid=m["case_id"];labels=(label,reg["reduced"])
    rosters=[expected_roster(reactions,n,cid) for n in labels]
    if roster(m["donor_reactions"])!=rosters[0] or roster(m["reduced_reactions"])!=rosters[1]:raise ValueError("D10 reaction roster mismatch")
    keys=sorted({x[1] for r in rosters for x in r});families=[set(x[1] for x in r) for r in rosters]
    refs=[points[(points.mechanism==n)&(points.case_id==cid)] for n in labels]
    c3=refs[0][refs[0].species=="CH3"];lo,hi=c3.z_m.astype(float).min(),c3.z_m.astype(float).max()
    states={};info=[];replays=[]
    for level in LEVELS:
        with np.load(folder/f"{level}.npz",allow_pickle=False) as z:raw={k:z[k] for k in z.files}
        a,b=[unpack(raw,n) for n in ("a","b")]
        z,common,omitted,corr,native_T,T,_=aligned(a,b,case)
        for k,w in (("z",z),("common",np.array(common)),("omitted",omitted),("normalization_correction",corr),("native_T",native_T),("common_T",T),("families",np.array(keys)),("evaluations",np.array(EVALS))):
            if not np.array_equal(raw[k],w):raise ValueError("Projected-state identity mismatch: "+k)
        if level=="extra":replays=[source_replay(a,refs[0]),source_replay(b,refs[1])]
        for i,k in enumerate(EVALS):
            native_model=0 if i in (0,2,3) else 1
            absent=[j for j,s in enumerate(keys) if s not in families[native_model]]
            if np.any(raw["production"][i,absent]) or np.any(raw["destruction"][i,absent]):raise ValueError("Absent family has nonzero source")
        states[level]=raw
        for scope,x,y in (("original_domain",float(z[0]),float(z[-1])),("measured_CH3_window",lo,hi)):
            nodes=np.r_[x,z[(z>x)&(z<y)],y]
            om=np.stack([np.interp(nodes,z,v) for v in omitted])
            val,dec,scale,closure,residual=diagnostic_rows(z,raw["production"],raw["destruction"],raw["intrinsic"],keys,x,y)
            info.append(dict(level=level,scope=scope,grid_points=len(z),common_species=len(common),donor_omitted_max=float(om[0].max()),reduced_omitted_max=float(om[1].max()),
                             donor_omitted_mean=float(np.trapezoid(om[0],nodes)/(y-x)),reduced_omitted_mean=float(np.trapezoid(om[1],nodes)/(y-x)),
                             donor_temperature_change_max_K=float(np.max(abs(native_T[0]-T))),reduced_temperature_change_max_K=float(np.max(abs(native_T[1]-T))),
                             projection_attention=bool(np.max(om)>PROJECTION_ATTENTION),closure=closure,decomposition_closure=residual,scale=scale))
            states[level,scope]=(val,dec,scale)
    summary=[];by_family=[];eval_rows=[]
    for scope in SCOPES:
        f,fd,fs=states["fine",scope];e,ed,es=states["extra",scope]
        scale=max(fs,es)
        # Compare all integrated raw evaluations and split terms, familywise and total.
        changes=[np.max(abs(f-e)),np.max(abs(f.sum(axis=-1)-e.sum(axis=-1)))]
        for k in ed:changes.extend([np.max(abs(fd[k]-ed[k])),np.max(abs(fd[k].sum(axis=-1)-ed[k].sum(axis=-1)))])
        grid=float(max(changes)/scale)
        native_errors=[native_replay(e[i],keys,reactions,n,cid,scope) for i,n in enumerate(labels)]
        if max(native_errors)>NATIVE_BUDGET_REPLAY:raise ValueError("Archived D10 union-grid native-budget replay failed")
        total={k:float(v[2].sum()) for k,v in ed.items()}
        summary.append(dict(scope=scope,grid_change=grid,grid_pass=bool(grid<=GRID_GATE),donor_native_budget_replay=native_errors[0],reduced_native_budget_replay=native_errors[1],
                            donor_source_replay=replays[0],reduced_source_replay=replays[1],native_scale=es,**total))
        for j,s in enumerate(keys):
            family={k:float(v[2,j]) for k,v in ed.items()}
            row=dict(scope=scope,signature=s,donor_present=s in families[0],reduced_present=s in families[1],**family)
            row.update(native_gap_over_gross=family["native_gap"]/es,chemistry_over_gross=family["chemistry"]/es,state_over_gross=family["state"]/es,projection_over_gross=family["projection"]/es)
            by_family.append(row)
            for i,k in enumerate(EVALS):
                eval_rows.append(dict(scope=scope,signature=s,evaluation=k,production=float(e[i,0,j]),destruction=float(e[i,1,j]),net=float(e[i,2,j])))
    return summary,by_family,eval_rows,info

def run(dataset,archive,d9reg,d10reg,d10archive,d11reg,d11archive,d11provenance,registry,isolated,output):
    reg,prior,d10,points,cases,provenance,reactions,budgets=load_inputs(dataset,archive,d9reg,d10reg,d10archive,d11reg,d11archive,d11provenance,registry)
    status=[];allsummary=[];allfamilies=[];allevals=[];allinfo=[]
    for label in reg["donors"]:
        for cid in reg["cases"]:
            ident=dict(mechanism=label,reduced=reg["reduced"],case_id=cid)
            folder=isolated/f"{label}__{cid}"
            try:
                m=json.loads((folder/"manifest.json").read_text());manifest_identity(m,reg,d10,label,cid)
                if m["donor_source"]=="pinned_D11_baseline" and m["donor_d11_member_sha256"]!=provenance["baseline_member_sha256"][f"{label}__{cid}"]:raise ValueError("D11 member identity mismatch")
                s,rows,ev,inf=audit_case(folder,m,reg,cases[cid],points,reactions)
                wanted="pass" if all(x["grid_pass"] for x in s) else "decomposition_grid_failed"
                if m["status"]!=wanted:raise ValueError("D12 manifest status mismatch")
                for name,r,k in (("summary",s,["scope"]),("families",rows,["scope","signature"]),("evaluations",ev,["scope","signature","evaluation"]),("numerical",inf,["scope","level"])):
                    compare_reported(folder/(name+".csv"),r,k)
                accepted=wanted=="pass"
                status.append(dict(**ident,status=wanted,donor_source=m["donor_source"],projection_attention=any(x["projection_attention"] for x in inf)))
                for dest,r in ((allsummary,s),(allfamilies,rows),(allevals,ev),(allinfo,inf)):dest.extend(dict(**ident,accepted=accepted,**x) for x in r)
            except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError) as e:
                status.append(dict(**ident,status="missing_or_inadmissible",reason=str(e)))
    output.mkdir(parents=True,exist_ok=True)
    for name,rows in (("status",status),("summary",allsummary),("families",allfamilies),("evaluations",allevals),("numerical",allinfo)):
        pd.DataFrame(rows).to_csv(output/(name+".csv"),index=False)
    summary=dict(expected_pairs=20,passes=sum(x["status"]=="pass" for x in status),grid_failures=sum(x["status"]=="decomposition_grid_failed" for x in status),missing_or_inadmissible=sum(x["status"]=="missing_or_inadmissible" for x in status),baseline_mechanisms_unchanged=True)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");print(json.dumps(summary));return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("dataset","archive","d9reg","d10reg","d10archive","d11reg","d11archive","d11provenance","registry","isolated","output"):p.add_argument("--"+n,type=Path,required=True)
    run(**vars(p.parse_args()))
