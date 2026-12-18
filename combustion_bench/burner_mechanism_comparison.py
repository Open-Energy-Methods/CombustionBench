"""Common fixed-temperature burner protocol for source-pinned mechanism comparison.

No measured species are used in initialization. A rate-continuation path is
an initialization strategy only; all scoring uses the original rates.
"""
import time
import numpy as np
import cantera as ct
from combustion_bench.burner_profiles import (
    validate_profile,checked_snapshot,at_points,score_profile,outlet_extension_case,
    relative_profile_change,accuracy_diagnostics,NUMERICAL_CHANGE_LIMIT,
)
PILOT_CASES=("G2023_P1_H25_PHI08","G2023_P1_H75_PHI12",
             "G2023_P3_H50_PHI08","G2023_P3_H50_PHI12",
             "G2023_P5_H75_PHI08","G2023_P5_H25_PHI12")
LABELS=("GRI30","CRECK159_first","CRECK159_last","RMech1","RMech2")
RATE_STEPS=(.05,.2,.5,1.)

def seed_profiles(case,gas,grid,T):
    """Temperature-aligned inlet/equilibrium blend, not fit to species data."""
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    yin=gas.Y.copy()
    # Equilibrium composition at maximum imposed temperature, with same elements.
    gas.TP=float(max(T)),case["pressure_Pa"];gas.equilibrate("TP")
    yend=gas.Y.copy()
    progress=np.maximum.accumulate(np.clip((T-T[0])/max(float(max(T)-T[0]),1.),0.,1.))
    Y=yin[:,None]*(1-progress)+yend[:,None]*progress
    u=[]
    for j,t in enumerate(T):
        gas.TPY=float(t),case["pressure_Pa"],Y[:,j]
        u.append(case["mdot_kg_m2_s"]/gas.density)
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    return Y,np.asarray(u)

def initialize(case,mechanism,z,T):
    gas=ct.Solution(mechanism)
    if np.min(T)<gas.min_temp or np.max(T)>gas.max_temp:
        raise RuntimeError("Prescribed temperature outside common mechanism thermodynamic domain")
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    grid=np.unique(np.r_[np.linspace(0,z[-1],31),z]);tg=np.interp(grid,z,T)
    Y,u=seed_profiles(case,gas,grid,tg)
    f=ct.BurnerFlame(gas,grid=grid)
    f.burner.mdot=case["mdot_kg_m2_s"]
    f.burner.T=case["burner_T_K"];f.burner.X=gas.X.copy()
    f.set_initial_guess()
    f.transport_model="mixture-averaged";f.soret_enabled=False
    f.flame.set_fixed_temp_profile(z/z[-1],T);f.energy_enabled=False
    f.flame.set_values("T",tg)
    f.flame.set_values("velocity",u)
    for k,name in enumerate(gas.species_names):f.flame.set_values(name,Y[k])
    # Moderate initialization tolerance; all final snapshots use tighter original gates.
    f.flame.set_steady_tolerances(default=(1e-6,1e-11))
    f.flame.set_transient_tolerances(default=(1e-5,1e-10))
    f.max_time_step_count=800
    return gas,f

def solve_nominal(case,mechanism):
    z=np.asarray(case["z_m"],dtype=float);T=np.asarray(case["T_K"],dtype=float)
    validate_profile(z,T,case["burner_T_K"])
    start=time.perf_counter();attempts=[]
    gas,f=initialize(case,mechanism,z,T)
    try:
        # Fixed grid initialization before refinement: avoid grid changes while
        # establishing the initial reacting solution.
        f.solve(loglevel=0,auto=False,refine_grid=False)
        strategy="temperature_aligned"
        attempts.append(dict(stage="direct",status="converged"))
    except ct.CanteraError as err:
        attempts.append(dict(stage="direct",status="failed",error=str(err)))
        gas,f=initialize(case,mechanism,z,T)
        strategy="temperature_aligned_rate_continuation"
        try:
            for factor in RATE_STEPS:
                f.gas.set_multiplier(factor)
                f.solve(loglevel=0,auto=False,refine_grid=False)
                attempts.append(dict(stage="rate_continuation",rate_multiplier=factor,status="converged"))
        finally:
            f.gas.set_multiplier(1.)
    # Restore the exact author-specified reaction rates before either snapshot.
    f.gas.set_multiplier(1.)
    if any(abs(f.gas.multiplier(i)-1.)>1e-15 for i in range(gas.n_reactions)):
        raise RuntimeError("Rate restoration failed")
    f.flame.set_steady_tolerances(default=(1e-8,1e-13))
    f.flame.set_transient_tolerances(default=(1e-6,1e-12))
    f.set_refine_criteria(ratio=3.,slope=.1,curve=.2,prune=0.)
    f.solve(loglevel=0,auto=False)
    coarse=checked_snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    f.set_refine_criteria(ratio=2.5,slope=.05,curve=.1,prune=0.)
    f.solve(loglevel=0,auto=False)
    fine=checked_snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
    if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:
        raise RuntimeError("Final transport/energy configuration mismatch")
    return coarse,fine,dict(strategy=strategy,attempts=attempts,wall_seconds=time.perf_counter()-start)

def assess(case,label,mechanism):
    """Score only on original measured coordinates and retain unsupported species."""
    coarse,fine,base_info=solve_nominal(case,mechanism)
    ec,ef,ext_info=solve_nominal(outlet_extension_case(case),mechanism)
    meta=dict(mechanism=label,case_id=case["case_id"],mode="mixture_averaged",temperature_offset_K=0.)
    scores=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        if name not in fine["species_names"]:
            scores.append(dict(**meta,species=name,n=len(rows),status="unsupported_species"))
            points.extend(dict(**meta,**r,status="unsupported_species") for r in rows)
            continue
        z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
        a=at_points(coarse,name,z);b=at_points(fine,name,z);c=at_points(ec,name,z);d=at_points(ef,name,z)
        s=score_profile(z,m,a,b)
        ext_grid=relative_profile_change(c,d);outlet=relative_profile_change(b,d)
        passed=s["grid_gate"] and ext_grid<=NUMERICAL_CHANGE_LIMIT and outlet<=NUMERICAL_CHANGE_LIMIT
        state="pass" if passed else "numerical_gate_failed"
        scores.append(dict(**meta,species=name,status=state,**s,
                            extended_grid_relative_change=ext_grid,outlet_relative_change=outlet,
                            extended_grid_gate=bool(ext_grid<=NUMERICAL_CHANGE_LIMIT),outlet_gate=bool(outlet<=NUMERICAL_CHANGE_LIMIT),
                            **accuracy_diagnostics(name,m,b)))
        points.extend(dict(**meta,**r,status=state,predicted_X=float(v),extended_domain_predicted_X=float(w),
                           residual_X=float(v-r["measured_X"])) for r,v,w in zip(rows,b,d,strict=True))
    passed=all(r["status"] in ("pass","unsupported_species") for r in scores) and any(r["species"]=="CO" and r["status"]=="pass" for r in scores)
    keys=("grid_points","mass_flux_residual","composition_residual","fixed_temperature_residual_K")
    status=dict(**meta,status="pass" if passed else "numerical_gate_failed",
                domain_m=float(case["z_m"][-1]),extended_domain_m=float(ef["grid_m"][-1]),
                base_strategy=base_info["strategy"],extended_strategy=ext_info["strategy"],
                wall_seconds=base_info["wall_seconds"]+ext_info["wall_seconds"],
                **{k:fine[k] for k in keys},**{"extended_"+k:ef[k] for k in keys})
    return status,scores,points,dict(base=base_info,extended=ext_info)
