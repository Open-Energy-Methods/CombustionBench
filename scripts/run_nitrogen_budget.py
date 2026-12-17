"""Matched stage-resolved nitrogen pathway accounting for accepted mechanisms."""
import sys,json,hashlib,platform,itertools
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.mechanism_compare import primary_for
from combustion_bench.quench import study_case,pollutant_metrics
from combustion_bench.nitrogen_budget import psr_budget,parcel_budget,mix_budget,ensure_closure

CASES=(("representative_CH4",20.,0.,.55,.25),("representative_H2",20.,30.,.55,.25),("lean_CH4",5.,0.,.45,.5),("lean_H2",5.,30.,.45,.5))
CONDUCTANCES=(0.,1e5,5e5)

def main():
    out=ROOT/"results/nitrogen_budget";out.mkdir(parents=True,exist_ok=True)
    alt=ROOT/"data/mechanisms/CRECK159.yaml";src=json.loads((alt.parent/"source.json").read_text())
    if src.get("status")!="preflight_passed" or src.get("label")!="CRECK159" or hashlib.sha256(alt.read_bytes()).hexdigest()!=src["sha256"]:raise RuntimeError("Alternative mechanism integrity failed")
    records={k:[] for k in ("closure","families","reactions","states")}
    refinement=[];endpoints=[];mixing=[]
    def add(meta,result):
        ensure_closure(result)
        for k,rows in result.items():records[k].extend(dict(**meta,**r) for r in rows)
    def refine(meta,coarse,fine):
        ensure_closure(coarse);ensure_closure(fine)
        for a,b in zip(coarse["families"],fine["families"],strict=True):
            assert all(a[k]==b[k] for k in ("stage","time_ms","pool","family"))
            x=a["net_mol_N_per_kg_primary"];y=b["net_mol_N_per_kg_primary"]
            diff=abs(x-y);tol=4e-8+.006*max(abs(x),abs(y))
            refinement.append(dict(**meta,stage=b["stage"],time_ms=b["time_ms"],pool=b["pool"],family=b["family"],coarse=x,fine=y,abs_delta=diff,tolerance=tol,passed=bool(diff<=tol)))
        if not all(r["passed"] for r in refinement):raise RuntimeError("Family contribution refinement failed")
    def endpoint(meta,stage,t,a,b):
        for k in ("T_K","NO_mol_per_kg_primary","NO2_mol_per_kg_primary","NOx_mol_per_kg_primary"):
            diff=abs(a[k]-b[k]);tol=.001 if k=="T_K" else 1e-9+1e-3*abs(b[k])
            endpoints.append(dict(**meta,stage=stage,time_ms=t,field=k,audit=a[k],reference=b[k],abs_delta=diff,tolerance=tol))
            if diff>tol:raise RuntimeError("Stage endpoint reproduction failed")
    def state_metrics(state):
        return {k.replace("_mol_N_per_kg_primary","_mol_per_kg_primary"):v for k,v in state.items()}
    for label,mech in (("GRI30","gri30.yaml"),("CRECK159",str(alt.resolve()))):
        for case,p,h,phi,air in CASES:
            meta=dict(mechanism=label,case=case,p_bar=p,h2_vol_pct=h,phi_primary=phi,air_mass_per_primary=air)
            primary,info,fresh,psr=primary_for(mech,h,phi,p,return_stages=True)
            fixed=dict(**meta,specific_UA_W_per_kg_K=0.)
            add(fixed,psr_budget(fresh,psr,info["actual_psr_ms"],mass_residual=info["psr_mass_residual"],flow_residual=info["psr_flow_residual"]))
            coarse,_=parcel_budget(psr,1.,0.,(10.,),"PFR",n=800)
            fine,exit_state=parcel_budget(psr,1.,0.,(10.,),"PFR",n=1600)
            refine(fixed,coarse,fine);add(fixed,fine)
            endpoint(fixed,"PFR",10.,state_metrics(fine["states"][-1]),pollutant_metrics(primary,1.))
            mixed,mixrows=mix_budget(primary,air)
            mixing.extend(dict(**meta,**r) for r in mixrows)
            for u in CONDUCTANCES:
                tag=dict(**meta,specific_UA_W_per_kg_K=u)
                coarse,_=parcel_budget(mixed,1.+air,u,(1.,5.,20.),"quench",n=800)
                fine,_=parcel_budget(mixed,1.+air,u,(1.,5.,20.),"quench",n=1600)
                refine(tag,coarse,fine);add(tag,fine)
                reference=study_case(primary,air,u,n_per_interval=320)
                for a,b in zip(fine["states"],reference,strict=True):
                    endpoint(tag,"quench",a["time_ms"],state_metrics(a),{k[5:]:v for k,v in b.items() if k.startswith("exit_")})
    data={k:pd.DataFrame(v) for k,v in records.items()}
    assert len(data["closure"])==616 and len(data["states"])==88 and len(endpoints)==320 and len(mixing)==56
    assert data["closure"].passed.all()
    for k,d in data.items():d.to_csv(out/(k+".csv"),index=False)
    for k,v in (("refinement",refinement),("endpoint_checks",endpoints),("mixing",mixing)):pd.DataFrame(v).to_csv(out/(k+".csv"),index=False)
    c=data["closure"];f=data["families"];s=data["states"]
    keys=["mechanism","case","specific_UA_W_per_kg_K","stage","time_ms","pool"]
    summed=f.groupby(keys,as_index=False).net_mol_N_per_kg_primary.sum().merge(c[keys+["integrated_net"]],on=keys,validate="one_to_one")
    discrepancy=float((summed.net_mol_N_per_kg_primary-summed.integrated_net).abs().max())
    if discrepancy>1e-10:raise RuntimeError("Family partition failed")
    manifest=dict(python=platform.python_version(),cantera=ct.__version__,numpy=np.__version__,pandas=pd.__version__,alternative_source=src,source_sha256=hashlib.sha256((ROOT/"combustion_bench/nitrogen_budget.py").read_bytes()).hexdigest(),stage_checkpoints=len(s),pool_closure_checks=len(c),endpoint_checks=len(endpoints),mix_checks=len(mixing),family_refinement_checks=len(refinement),reaction_records=len(data["reactions"]),max_abs_inventory_residual=float(c.absolute_residual.max()),max_error_to_tolerance=float((c.absolute_residual/c.tolerance).max()),max_energy_residual=float(c.energy_residual_scaled.max()),max_family_partition_discrepancy=discrepancy,max_refinement_error_to_tolerance=float(max(x["abs_delta"]/x["tolerance"] for x in refinement)))
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(manifest,indent=2))
    print("Selected stage NOx changes")
    print(c[(c.pool=="NOx") & (((c.stage=="PSR")|(c.stage=="PFR"))|((c.stage=="quench")&(c.time_ms==20)&(c.specific_UA_W_per_kg_K==5e5)))][["mechanism","case","stage","actual_delta"]].to_string(index=False))
    print("Lean H2 strong-cooling NO2 pathway contributions at 20 ms")
    print(f[(f.case=="lean_H2")&(f.stage=="quench")&(f.time_ms==20)&(f.pool=="NO2")&(f.specific_UA_W_per_kg_K==5e5)][["mechanism","family","net_mol_N_per_kg_primary"]].to_string(index=False))
if __name__=="__main__":main()
