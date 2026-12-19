"""D20a: pinned, post-hoc topology and activity screening; no mechanism edits/solves."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def pinned(path, expected):
    if digest(path)!=expected: raise ValueError(f"Pin mismatch: {path}")
    return path

def classify(row, reduced_species, reduced_signatures):
    participants={s for side in json.loads(row["signature"]) for s,_ in side}
    collider=row["third_body"]
    if collider not in ("","M"): participants.add(collider)
    missing=sorted(participants-reduced_species)
    cls=("shared_stoichiometric_signature" if row["signature"] in reduced_signatures else
         "missing_signature_new_species" if missing else "missing_signature_existing_participants")
    return cls,missing

def integrate(z, v, lo, hi):
    if z.ndim!=1 or np.any(np.diff(z)<=0) or not z[0]<=lo<hi<=z[-1] or v.shape[-1]!=len(z) or not np.isfinite(v).all():
        raise ValueError("Invalid integration inputs")
    nodes=np.r_[lo,z[(z>lo)&(z<hi)],hi]
    return np.trapezoid(np.stack([np.interp(nodes,z,r) for r in v]),nodes,axis=-1)

def budget(raw, roster, lo, hi):
    ids=np.array([r["reaction_index"] for r in roster])
    if not np.array_equal(raw["reaction_indices"],ids):raise ValueError("Roster mismatch")
    a=np.array([r["reactant_CH3"] for r in roster])[:,None]
    b=np.array([r["product_CH3"] for r in roster])[:,None]
    f,r=raw["forward"],raw["reverse"]
    p=b*f+a*r;d=a*f+b*r;n=p-d
    # Match the D19 signed-rate and absolute-directional-activity convention.
    total=np.stack([p.sum(axis=0),d.sum(axis=0),n.sum(axis=0)])
    species=raw["species_rates"]
    if np.max(abs(total-species))/max(np.max(abs(species[:2])),1e-30)>1e-9:raise ValueError("CH3 rate closure")
    return np.stack([integrate(raw["z"],q,lo,hi) for q in (p,d,n,np.abs(p)+np.abs(d))],axis=1)

def run(registry, evidence, d18raw, d19raw, output):
    reg=json.loads(registry.read_text());prov=json.loads((evidence/"provenance.json").read_text())
    if not prov["independent_table_match"] or prov["workflow_run"]!=50550582560 or digest(registry)!=prov["registry_sha256"]:
        raise ValueError("D19 identity mismatch")
    with zipfile.ZipFile(pinned(evidence/"d19_aggregate_artifact.zip",prov["aggregate_artifact"]["sha256"])) as z:
        points=pd.read_csv(io.BytesIO(z.read("ch3_points.csv")))
        status=pd.read_csv(io.BytesIO(z.read("status.csv")))
        previous=pd.read_csv(io.BytesIO(z.read("family_budgets.csv")))
    if len(status)!=20 or set(status.status)!={"pass"}:raise ValueError("Incomplete D19")
    out=[];counts=[];inventories={}
    for c in reg["cases"]:
        comp="RMech2__"+c
        cdir=d18raw/comp; cpins=reg["baseline_members"][comp]
        cm=json.loads(pinned(cdir/"manifest.json",cpins["manifest.json"]).read_text())
        with np.load(pinned(cdir/"extra__baseline.npz",cpins["extra__baseline.npz"]),allow_pickle=False) as raw:
            rs=set(raw["species"].tolist())
        rsign={r["signature"] for r in cm["roster"]}
        if "RMech2" in inventories and inventories["RMech2"]!=(rs,cm["roster"]):raise ValueError("Reduced topology varies")
        inventories["RMech2"]=(rs,cm["roster"])
        for m in reg["donors"]:
            slot=m+"__"+c; old=d18raw/slot;new=d19raw/slot
            oldpins=reg["baseline_members"][slot];newpins=prov["raw_member_sha256"][slot]
            manifest=json.loads(pinned(old/"manifest.json",oldpins["manifest.json"]).read_text())
            nmanifest=json.loads(pinned(new/"manifest.json",newpins["manifest.json"]).read_text())
            roster=manifest["roster"]
            if nmanifest["roster"]!=roster or nmanifest["status"]!="pass":raise ValueError("Donor roster/status")
            family={i:k for k,ids in manifest["partition"].items() for i in ids}
            if set(family)!=set(r["reaction_index"] for r in roster):raise ValueError("Family coverage")
            classifications=[classify(r,rs,rsign) for r in roster]
            ref=points[(points.mechanism==m)&(points.case_id==c)&(points.vertex=="a0_b0")]
            lo,hi=float(ref.z_m.min()),float(ref.z_m.max())
            for state in ("baseline","double_zero"):
                arrays={}
                for grid in ("fine","extra"):
                    member=f"{grid}__{'baseline' if state=='baseline' else 'a4_b4'}.npz"
                    root,pins=(old,oldpins) if state=="baseline" else (new,newpins)
                    with np.load(pinned(root/member,pins[member]),allow_pickle=False) as raw:
                        actual=set(raw["species"].tolist())
                        if m in inventories and inventories[m]!=(actual,roster):raise ValueError("Donor topology varies")
                        inventories[m]=(actual,roster)
                        arrays[grid]=budget(raw,roster,lo,hi)
                fine,extra=arrays["fine"],arrays["extra"]
                gross=float(extra[:,3].sum())
                expected=previous[(previous.mechanism==m)&(previous.case_id==c)&(previous.scope=="measured_CH3_window")&(previous.vertex==("a0_b0" if state=="baseline" else "a4_b4"))&(previous.family=="all_CH3")].iloc[0]
                np.testing.assert_allclose(extra.sum(axis=0),expected[["production","destruction","net","absolute_activity"]].astype(float),rtol=1e-9,atol=1e-15)
                for i,(r,(category,missing)) in enumerate(zip(roster,classifications,strict=True)):
                    out.append(dict(mechanism=m,case_id=c,state=state,reaction_index=r["reaction_index"],equation=r["equation"],signature=r["signature"],rate_type=r["rate_type"],duplicate=r["duplicate"],third_body=r["third_body"],family=family[r["reaction_index"]],topology=category,missing_species=";".join(missing),production=extra[i,0],destruction=extra[i,1],net=extra[i,2],absolute_activity=extra[i,3],activity_fraction=extra[i,3]/max(gross,1e-30),net_fraction=extra[i,2]/max(gross,1e-30),grid_abs_difference_fraction=abs(fine[i,3]-extra[i,3])/max(gross,1e-30)))
            if c==reg["cases"][0]:
                for cat in sorted(set(k for k,_ in classifications)):
                    entries=[r for r,(k,_) in zip(roster,classifications,strict=True) if k==cat]
                    counts.append(dict(mechanism=m,species_count=len(inventories[m][0]),CH3_reaction_entries=len(roster),topology=cat,entries=len(entries),unique_signatures=len(set(r["signature"] for r in entries))))
    table=pd.DataFrame(out)
    if set(table.mechanism)!=set(reg["donors"]) or len(set(zip(table.mechanism,table.case_id)))!=20:raise ValueError("Incomplete coverage")
    # Shared signatures may have different kinetic laws, directionality, duplicates or efficiencies.
    # Treat CRECK transport variants separately; never count them as independent chemistry.
    grouped=table.groupby(["mechanism","case_id","state","topology"],as_index=False)[["activity_fraction","net_fraction","grid_abs_difference_fraction"]].sum()
    candidate=table[table.topology=="missing_signature_existing_participants"].groupby(["mechanism","case_id","state","signature"],as_index=False).agg(equations=("equation",lambda s:" | ".join(sorted(set(s)))),activity_fraction=("activity_fraction","sum"),net_fraction=("net_fraction","sum"),grid_abs_difference_fraction=("grid_abs_difference_fraction","sum"))
    output.mkdir(parents=True,exist_ok=True)
    for name,df in (("reaction_activity",table),("topology_counts",pd.DataFrame(counts)),("activity_by_topology",grouped),("existing_participant_candidates",candidate)):
        df.to_csv(output/(name+".csv"),index=False)
    summary=dict(protocol="D20a_pinned_structural_screen_v1",donor_condition_slots=20,analyzed_native_state_pairs=40,native_arrays=80,reaction_budget_rows=len(table),existing_participant_candidate_rows=len(candidate),new_flame_solves=0,new_mechanisms=0,no_rate_fit=True,reduced_species_count=len(inventories["RMech2"][0]),reduced_CH3_reaction_entries=len(inventories["RMech2"][1]),reduced_species=sorted(inventories["RMech2"][0]),input_d19_provenance_sha256=digest(evidence/"provenance.json"),input_d19_aggregate_sha256=prov["aggregate_artifact"]["sha256"],input_registry_sha256=digest(registry),source_D19_run=prov["workflow_run"])
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("registry","evidence","d18raw","d19raw","output"):p.add_argument("--"+k,type=Path,required=True)
    print(json.dumps(run(**vars(p.parse_args())),indent=2))
