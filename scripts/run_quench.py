"""Reproduce the v0.2-B cooling/dilution sensitivity; baseline untouched."""
import sys,itertools,json,platform,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import cantera as ct
import numpy as np
import pandas as pd
from combustion_bench.quench import primary_state,study_case,AIR_RATIOS,CONDUCTANCES,SAMPLE_MS

def main():
    out=ROOT/"results"/"quench";out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for p,h,phi in itertools.product((5.,20.),(0.,30.),(.45,.55,.60)):
        primary=primary_state(h,phi,p)
        for a,u in itertools.product(AIR_RATIOS,CONDUCTANCES):
            for row in study_case(primary,a,u):
                rows.append(dict(p_bar=p,h2_vol_pct=h,phi_primary=phi,psr_actual_ms=2.,pfr_ms=10.,**row))
    d=pd.DataFrame(rows)
    keys=["p_bar","h2_vol_pct","phi_primary","air_mass_per_primary","specific_UA_W_per_kg_K","quench_ms"]
    assert len(d)==324 and not d.duplicated(keys).any()
    assert np.isfinite(d[["exit_T_K","energy_residual_scaled","CO_chemical_retained_fraction"]]).all().all()
    d.to_csv(out/"quench_sweep.csv",index=False)
    # Pair same initial state, dilution and duration, comparing cooling against adiabatic chemistry.
    match=[k for k in keys if k!="specific_UA_W_per_kg_K"]
    a=d[d.specific_UA_W_per_kg_K==0][match+["exit_CO_mol_per_kg_primary","exit_T_K","exit_NOx_mol_per_kg_primary"]]
    cmp=d[d.specific_UA_W_per_kg_K>0].merge(a,on=match,suffixes=("","_adiabatic"),validate="many_to_one")
    cmp["CO_inventory_ratio_to_adiabatic"]=cmp.exit_CO_mol_per_kg_primary/cmp.exit_CO_mol_per_kg_primary_adiabatic
    cmp["NOx_inventory_ratio_to_adiabatic"]=cmp.exit_NOx_mol_per_kg_primary/cmp.exit_NOx_mol_per_kg_primary_adiabatic
    cmp.to_csv(out/"paired_cooling.csv",index=False)
    checks={k:float(d[k].abs().max()) for k in ("mass_residual","element_residual","pressure_residual","energy_residual_scaled","mix_element_residual","mix_enthalpy_residual_scaled","mix_species_residual","CO_mix_delta_mol_per_kg_primary","NOx_mix_delta_mol_per_kg_primary")}
    # Repeat selected extremes with doubled quadrature sampling; same physics and solver tolerances.
    refinement=[]
    for p,h,phi,a,u in [(5.,0.,.45,.5,5e5),(20.,30.,.60,0.,5e5),(20.,0.,.55,.25,1e5)]:
        primary=primary_state(h,phi,p)
        low=study_case(primary,a,u,n_per_interval=160);high=study_case(primary,a,u,n_per_interval=320)
        for l,r in zip(low,high):
            refinement.append(dict(p_bar=p,h2_vol_pct=h,phi_primary=phi,air_mass_per_primary=a,specific_UA_W_per_kg_K=u,quench_ms=l["quench_ms"],temperature_abs_delta_K=abs(l["exit_T_K"]-r["exit_T_K"]),CO_inventory_abs_delta=abs(l["exit_CO_mol_per_kg_primary"]-r["exit_CO_mol_per_kg_primary"]),heat_integral_abs_delta_J_kg=abs(l["heat_removed_J_per_kg_mixed"]-r["heat_removed_J_per_kg_mixed"])))
    ref=pd.DataFrame(refinement);ref.to_csv(out/"quadrature_refinement.csv",index=False)
    manifest=dict(python=platform.python_version(),cantera=ct.__version__,numpy=np.__version__,pandas=pd.__version__,mechanism="gri30.yaml",network_rows=len(d),paired_rows=len(cmp),primary_states=12,parcel_integrations=108,refinement_rows=len(ref),checks=checks,source_sha256=hashlib.sha256((ROOT/"combustion_bench/quench.py").read_bytes()).hexdigest())
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2))
    print(json.dumps(manifest,indent=2))
    print("Paired CO inventory ratio ranges by pressure and conductance")
    print(cmp.groupby(["p_bar","specific_UA_W_per_kg_K"]).CO_inventory_ratio_to_adiabatic.agg(["min","median","max"]).to_string())
    print("Quadrature refinement maxima",ref.select_dtypes("number")[["temperature_abs_delta_K","CO_inventory_abs_delta","heat_integral_abs_delta_J_kg"]].max().to_dict())
    print("Representative cases, CH4 phi=.55, 20 bar, dilution=.25, 5 ms")
    print(d[(d.p_bar==20)&(d.h2_vol_pct==0)&(d.phi_primary==.55)&(d.air_mass_per_primary==.25)&(d.quench_ms==5)][["specific_UA_W_per_kg_K","exit_T_K","exit_CO_ppmvd","exit_CO_mol_per_kg_primary","exit_NOx_mol_per_kg_primary"]].to_string(index=False))
if __name__=="__main__":main()
