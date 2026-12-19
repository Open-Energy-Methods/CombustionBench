"""D18 native CH3-consumption-side families, rate scaling and fixed-grid response."""
import json
import numpy as np
from combustion_bench.abstraction_response import (STEPS,BRANCHES,REPLAY,GRID,RATE_GRID,RATE_REPLAY,
    RESPONSE_REL,RESPONSE_FLOOR,RESTORE_REL,multiplier,native_checkpoint,central,response_diagnosis,native_metrics)
from combustion_bench.common_state_ch3 import family_roster,LEVELS
from combustion_bench.family_nested_attribution import bucket
from combustion_bench.c2_pathway_ablation import fresh,profile_metrics
from combustion_bench.burner_numerical_recovery import fixed_checkpoint,require_original_rates
from combustion_bench.burner_profiles import checked_snapshot,relative_profile_change
from combustion_bench.ch3_kinetic_diagnosis import directional_rates,closure_error,window_integral,RATE_CLOSURE_LIMIT

PROTOCOL="D18_native_methyl_consumption_response_v1"
TARGETS=("CH3+O","CH3+OH","CH3+O2","CH3+HO2","CH3+H_assoc","2CH3_assoc_C2H6","2CH3_other")
PARTITION=TARGETS+("CH4+H","CH4+OH","CH4+O","other_net_CH3","CH3_stoichiometric_spectator")
COMMON=TARGETS[:5]

def family(row):
    """Classify by exact higher-CH3 stoichiometric side, not equation direction.
    A reversible channel can produce methyl; the label is not a net flux claim.
    """
    sides=tuple(dict(side) for side in json.loads(row["signature"]))
    a,b=sides
    count=[x.get("CH3",0.) for x in sides]
    if sorted(count)!=sorted([row["reactant_CH3"],row["product_CH3"]]):raise ValueError("CH3 stoichiometry mismatch")
    if min(count)==max(count):return "CH3_stoichiometric_spectator"
    old=bucket(row["signature"])
    if old in PARTITION[7:10]:return old
    left,right=(a,b) if count[0]>count[1] else (b,a)
    if left=={"CH3":2.}:
        return "2CH3_assoc_C2H6" if right=={"C2H6":1.} else "2CH3_other"
    for r in ("O","OH","O2","HO2"):
        if left=={"CH3":1.,r:1.}:return "CH3+"+r
    if left=={"CH3":1.,"H":1.} and right=={"CH4":1.}:return "CH3+H_assoc"
    return "other_net_CH3"

def partition(rows):
    by={k:[] for k in PARTITION}
    for r in rows:by[family(r)].append(int(r["reaction_index"]))
    ids=sum(by.values(),[])
    if len(set(ids))!=len(rows) or any(not by[k] for k in COMMON+PARTITION[7:10]):raise ValueError("Incomplete methyl roster")
    return by

def stages(by):
    return ("baseline",)+tuple(f"{k}__{side}_{suffix}" for k in TARGETS if by[k] for _,side in BRANCHES for suffix in ("05","10","restored"))

def stage_info(stage,by):
    if stage=="baseline":return [],0.
    k,s=stage.split("__");side,suffix=s.split("_")
    if k not in TARGETS or not by[k] or stage not in stages(by):raise ValueError("Absent/invalid target")
    if suffix=="restored":return [],0.
    return by[k],dict(minus=-1,plus=1)[side]*dict(zip(("05","10"),STEPS))[suffix]

def all_rates(rgas,s,pressure,rows,ids,h):
    """All CH3-involving reactions, with signs retained and independent species-rate closure."""
    idx=[r["reaction_index"] for r in rows];a=[r["reactant_CH3"] for r in rows];b=[r["product_CH3"] for r in rows]
    expected=multiplier(rgas.n_reactions,ids,h)
    try:
        for i in ids:rgas.set_multiplier(float(np.exp(h)),i)
        np.testing.assert_array_equal([rgas.multiplier(i) for i in range(rgas.n_reactions)],expected)
        f=np.empty((len(idx),len(s["grid_m"])));r=np.empty_like(f);tot=np.empty((3,f.shape[1]));corr=0.
        k=rgas.species_index("CH3")
        for j,t in enumerate(s["T_K"]):
            raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
            corr=max(corr,float(np.max(abs(norm-raw))))
            if corr>1e-6:raise ValueError("Rate state projection gate")
            rgas.TPX=float(t),float(pressure),norm
            f[:,j]=rgas.forward_rates_of_progress[idx];r[:,j]=rgas.reverse_rates_of_progress[idx]
            tot[:,j]=[rgas.creation_rates[k],rgas.destruction_rates[k],rgas.net_production_rates[k]]
        p,d,n=directional_rates(f,r,a,b)
        if closure_error(p,d,n,tot)>RATE_CLOSURE_LIMIT:raise ValueError("Independent CH3 source closure")
        return f,r,tot,corr
    finally:rgas.set_multiplier(1.)

def campaign(case,path,native,rows,level,save,record):
    import cantera as ct
    initial=ct.Solution(path);rgas=ct.Solution(path)
    if family_roster(initial)[-1]!=rows or family_roster(rgas)[-1]!=rows:raise ValueError("Native roster mismatch")
    by=partition(rows);index=[r["reaction_index"] for r in rows]
    cp,correction=native_checkpoint(initial,native,case)
    expected_X=np.array([case["composition"].get(n,0.) for n in initial.species_names])
    def solve(gas,f,stage):
        ids,h=stage_info(stage,by);expected=multiplier(gas.n_reactions,ids,h)
        f.gas.set_multiplier(1.)
        for i in ids:f.gas.set_multiplier(float(np.exp(h)),i)
        f.solve(loglevel=0,auto=False,refine_grid=False)
        s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
        actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
        np.testing.assert_array_equal(actual,expected);np.testing.assert_array_equal(f.grid,cp["grid"])
        if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise ValueError("Native model changed")
        np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(f.burner.X,expected_X,rtol=1e-12,atol=1e-14)
        qf,qr,tot,rate_corr=all_rates(rgas,s,case["pressure_Pa"],rows,ids,h)
        save(level,stage,dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),
              species=np.array(gas.species_names),reaction_indices=np.array(index,dtype=int),multipliers=actual,forward=qf,reverse=qr,species_rates=tot,
              normalization_correction=np.array(rate_corr),log_factor=np.array(h),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X)))
        record(grid=level,stage=stage,log_factor=h,status="pass",grid_points=len(f.grid))
    gas,f=fresh(case,path,cp)
    try:solve(gas,f,"baseline");base=fixed_checkpoint(f)
    finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)
    for k in TARGETS:
        if not by[k]:continue
        for _,side in BRANCHES:
            gas,f=fresh(case,path,base)
            try:
                for suffix in ("05","10","restored"):solve(gas,f,f"{k}__{side}_{suffix}")
            finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)
    return correction

def validate_state(raw,native,case,rows,n,stage):
    z,T,X,Y,names=[raw[k] for k in ("z","T","X","Y","species")]
    if not np.array_equal(z,native["z"]) or not np.array_equal(names,native["species"]) or X.shape!=(len(names),len(z)) or Y.shape!=X.shape or T.shape!=z.shape or not all(np.isfinite(v).all() for v in (z,T,X,Y)):raise ValueError("Invalid native state")
    temp=float(np.max(abs(T-np.interp(z,case["z_m"],case["T_K"]))))
    u,rho=raw["velocity"],raw["density"]
    if u.shape!=z.shape or rho.shape!=z.shape or not np.isfinite(u).all() or not np.isfinite(rho).all() or np.min(rho)<=0:raise ValueError("Invalid flow")
    mass=float(np.max(abs(rho*u-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"])
    close=float(max(np.max(abs(X.sum(axis=0)-1.)),np.max(abs(Y.sum(axis=0)-1.))))
    if temp>1 or mass>1e-4 or close>1e-6 or np.min(Y)<-1e-8:raise ValueError("Raw state gate")
    if not np.array_equal(raw["boundary"],native["boundary"]) or not np.array_equal(raw["inlet_X"],native["inlet_X"]):raise ValueError("Boundary mismatch")
    ids,h=stage_info(stage,partition(rows));idx=[r["reaction_index"] for r in rows]
    if not np.array_equal(raw["reaction_indices"],idx) or float(raw["log_factor"])!=h or not np.array_equal(raw["multipliers"],multiplier(n,ids,h)):raise ValueError("Invalid intervention vector")
    a=[r["reactant_CH3"] for r in rows];b=[r["product_CH3"] for r in rows]
    p,d,total=directional_rates(raw["forward"],raw["reverse"],a,b)
    if p.shape!=(len(rows),len(z)):raise ValueError("Rate size")
    err=closure_error(p,d,total,raw["species_rates"]);corr=float(raw["normalization_correction"])
    if err>RATE_CLOSURE_LIMIT or not 0<=corr<=1e-6:raise ValueError("Rate closure/projection gate")
    return dict(mass_residual=mass,composition_residual=close,fixed_temperature_residual_K=temp,rate_state_correction=corr,source_closure=err)

def budget_array(raw,rows,lo,hi):
    a=[r["reactant_CH3"] for r in rows];b=[r["product_CH3"] for r in rows]
    p,d,n=directional_rates(raw["forward"],raw["reverse"],a,b)
    return np.stack([window_integral(raw["z"],q,lo,hi) for q in (p,d,n,np.abs(p)+np.abs(d))],axis=1)
