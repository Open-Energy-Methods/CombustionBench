"""v0.3-A attribution of the v0.2-B cooling observations."""
import sys,itertools,json,platform,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.quench import primary_state,study_case
from combustion_bench.reaction_budget import trace,require_closure,CLOSURE_RTOL,CLOSURE_ATOL
CASES=(("representative_CH4",20.,0.,.55,.25),("representative_H2",20.,30.,.55,.25),("lean_CH4",5.,0.,.45,.5),("lean_H2",5.,30.,.45,.5))
CONDUCTANCES=(0.,1e5,5e5)
def main():
    out=ROOT/"results"/"reaction_budget";out.mkdir(parents=True,exist_ok=True)
    records={k:[] for k in ("snapshots","paths","closure","time_trace")}
    refinement=[];baseline=[]
    for case,p,h,phi,a in CASES:
        primary=primary_state(h,phi,p)
        for u in CONDUCTANCES:
            meta=dict(case=case,p_bar=p,h2_vol_pct=h,phi_primary=phi,air_mass_per_primary=a,specific_UA_W_per_kg_K=u)
            coarse=trace(primary,a,u,n=800);fine=trace(primary,a,u,n=1600)
            require_closure(fine)
            for k,rows in fine.items():records[k].extend(dict(**meta,**r) for r in rows)
            # Verify endpoints against the unchanged v0.2-B model.
            previous=study_case(primary,a,u,n_per_interval=320)
            for old,new in zip(previous,fine["snapshots"][1:]):
                assert abs(old["quench_ms"]-new["time_ms"])<1e-9
                for field,of in (("T_K","exit_T_K"),("CO_mol_per_kg_primary","exit_CO_mol_per_kg_primary"),("NO_mol_per_kg_primary","exit_NO_mol_per_kg_primary"),("NO2_mol_per_kg_primary","exit_NO2_mol_per_kg_primary")):
                    diff=abs(old[of]-new[field]);tol=1e-3 if field=="T_K" else 1e-9+1e-3*abs(old[of])
                    if diff>tol:raise RuntimeError("Baseline endpoint mismatch")
                    baseline.append(dict(**meta,time_ms=new["time_ms"],field=field,baseline=old[of],audit=new[field],abs_delta=diff,tolerance=tol))
            for x,y in zip(coarse["closure"],fine["closure"]):
                assert x["species"]==y["species"] and x["time_ms"]==y["time_ms"]
                scale=max(abs(y["initial_inventory"]),abs(y["exit_inventory"]),abs(y["actual_delta"]),1e-10)
                diff=abs(x["integrated_net"]-y["integrated_net"])
                refinement.append(dict(**meta,time_ms=y["time_ms"],species=y["species"],coarse_residual=x["scaled_residual"],fine_residual=y["scaled_residual"],net_abs_delta=diff,net_scaled_delta=diff/scale))
                if diff>2*CLOSURE_ATOL+2*CLOSURE_RTOL*scale:raise RuntimeError("Budget sampling refinement gate failed")
    frames={k:pd.DataFrame(v) for k,v in records.items()}
    for k,d in frames.items():d.to_csv(out/(k+".csv"),index=False)
    cl=frames["closure"];paths=frames["paths"];sn=frames["snapshots"]
    assert len(cl)==180 and len(sn)==48 and cl.closure_pass.all()
    # Rank contributions by absolute integrated signed amount (not perturbation sensitivity).
    keys=["case","specific_UA_W_per_kg_K","time_ms","species"]
    ranked=paths.assign(abs_net=paths.net_mol_per_kg_primary.abs()).sort_values(keys+["abs_net"],ascending=[True]*len(keys)+[False])
    top=ranked.groupby(keys,sort=False).head(8)
    top.to_csv(out/"top_reactions.csv",index=False)
    pd.DataFrame(refinement).to_csv(out/"sampling_refinement.csv",index=False)
    pd.DataFrame(baseline).to_csv(out/"baseline_endpoint_check.csv",index=False)
    # CO + OH <=> CO2 + H, orientation-independent equation identity via species sets.
    # GRI reaction IDs stay in the output; do not merge duplicate equations by string.
    gas=ct.Solution("gri30.yaml")
    idx=[j for j,r in enumerate(gas.reactions()) if (r.reactants=={"CO":1.,"OH":1.} and r.products=={"CO2":1.,"H":1.}) or (r.products=={"CO":1.,"OH":1.} and r.reactants=={"CO2":1.,"H":1.})]
    assert idx
    co=paths[(paths.species=="CO") & paths.reaction_index.isin(idx)].groupby(keys,as_index=False)[["net_mol_per_kg_primary","gross_production_mol_per_kg_primary","gross_destruction_mol_per_kg_primary"]].sum()
    co=co.merge(cl[keys+["actual_delta","initial_inventory","exit_inventory"]],on=keys,validate="one_to_one")
    co["signed_fraction_of_net_CO_change"]=np.divide(co.net_mol_per_kg_primary,co.actual_delta,out=np.full(len(co),np.nan),where=co.actual_delta.abs()>1e-12)
    co.to_csv(out/"co_oh_budget.csv",index=False)
    summary=dict(source_sha256=hashlib.sha256((ROOT/"combustion_bench/reaction_budget.py").read_bytes()).hexdigest(),python=platform.python_version(),cantera=ct.__version__,mechanism="gri30.yaml",numpy=np.__version__,pandas=pd.__version__,primary_states=4,trajectories=12,refined_trajectories=12,closure_rows=len(cl),baseline_checks=len(baseline),max_scaled_closure=float(cl.scaled_residual.max()),max_abs_closure=float(cl.abs_residual.max()),max_energy_residual=float(cl.energy_residual_scaled.max()),max_refinement_scaled_delta=float(pd.DataFrame(refinement).net_scaled_delta.max()),max_baseline_temperature_delta_K=float(pd.DataFrame(baseline).query("field=='T_K'").abs_delta.max()),co_oh_reaction_indices=idx)
    (out/"manifest.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
    print("Representative methane 5 ms CO + OH integrated contribution")
    print(co[(co.case=="representative_CH4") & (co.time_ms==5.)][["specific_UA_W_per_kg_K","actual_delta","net_mol_per_kg_primary","signed_fraction_of_net_CO_change"]].to_string(index=False))
    print("Representative methane checkpoints")
    print(sn[(sn.case=="representative_CH4") & (sn.time_ms==5.)][["specific_UA_W_per_kg_K","T_K","OH_mole_fraction","CO_mol_per_kg_primary","CO_equilibrium_mol_per_kg_primary"]].to_string(index=False))
if __name__=="__main__":main()
