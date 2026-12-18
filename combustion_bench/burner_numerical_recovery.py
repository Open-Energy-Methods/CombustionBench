"""D5: bounded initialization recovery and explicit grid/domain ladder.
All scored states use unchanged kinetics, temperature knots and boundary data.
"""
import numpy as np
import cantera as ct
from combustion_bench.burner_profiles import (
    validate_profile, checked_snapshot, at_points, score_profile,
    relative_profile_change, accuracy_diagnostics, NUMERICAL_CHANGE_LIMIT,
)
from combustion_bench.burner_mechanism_comparison import initialize, PILOT_CASES, LABELS

ANCHOR=PILOT_CASES[0]
SLOTS=tuple(("GRI30", c) for c in PILOT_CASES)+tuple((m, ANCHOR) for m in LABELS if m!="GRI30")
DOMAINS=(1.,1.25,1.5)
GRIDS=((3.,.1,.2),(2.5,.05,.1),(2.,.025,.05))
# Numerical diagnostic only. The D3/D4 3% threshold is unchanged.
MAX_ATTEMPTS=40
MIN_STEP=.0005

def continuation(advance, rollback, record, max_attempts=MAX_ATTEMPTS):
    """Advance from a successful zero-rate state; never accept a failed iterate."""
    accepted=0.;step=.02
    for _ in range(max_attempts):
        target=min(1.,accepted+step)
        error=advance(target)
        record(stage="rate_trial",from_factor=accepted,to_factor=target,
               status="pass" if error is None else "failed",error=error)
        if error is None:
            accepted=target
            if accepted==1.:return
            step=min(.2,step*1.5)
        else:
            rollback(accepted)
            record(stage="rollback",to_factor=accepted,status="pass")
            step*=.5
            if step<MIN_STEP:break
    raise RuntimeError(f"Rate continuation exhausted at {accepted:.8g}; no scored state")

def extended_case(case,factor):
    if factor not in DOMAINS:raise ValueError("Unregistered domain")
    z,T=map(lambda k:np.asarray(case[k],dtype=float),("z_m","T_K"))
    validate_profile(z,T,case["burner_T_K"])
    return dict(case,z_m=np.r_[z,z[-1]*factor],T_K=np.r_[T,T[-1]]) if factor>1 else dict(case,z_m=z.copy(),T_K=T.copy())

def set_seed(case,gas,f,previous=None):
    """Seed from uniform inlet or previously computed solution (no measured species)."""
    z,T=case["z_m"],case["T_K"];grid=np.asarray(f.grid);tg=np.interp(grid,z,T)
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    X=np.tile(gas.X[:,None],(1,len(grid)))
    if previous is not None:
        if list(gas.species_names)!=previous["species_names"]:raise ValueError("Seed mechanism mismatch")
        if grid[-1]<previous["grid_m"][-1]:raise ValueError("Seed must not truncate previous domain")
        X=np.array([np.interp(grid,previous["grid_m"],x) for x in previous["X"]])
    Y=np.empty_like(X);u=[]
    for j,t in enumerate(tg):
        gas.TPX=float(t),case["pressure_Pa"],X[:,j]
        Y[:,j]=gas.Y;u.append(case["mdot_kg_m2_s"]/gas.density)
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    f.flame.set_values("T",tg);f.flame.set_values("velocity",np.array(u))
    for k,name in enumerate(gas.species_names):f.flame.set_values(name,Y[k])

def require_original_rates(f,gas):
    if not all(f.gas.multiplier(i)==1. for i in range(gas.n_reactions)):
        raise RuntimeError("Rate restoration failed")
    if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:
        raise RuntimeError("Final transport/energy mismatch")

def checkpoint_names(f):
    # This protocol is the unstrained, neutral, prescribed-T burner problem;
    # Cantera lists other Flow1D components but rejects access to unused
    # spread-rate/radial-momentum/electric-field variables.
    names=("velocity","T",*f.gas.species_names)
    if not set(names)<=set(f.flame.component_names):
        raise RuntimeError("Missing burner solution components")
    if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:
        raise RuntimeError("Unexpected checkpoint configuration")
    return names

def fixed_checkpoint(f):
    """Own copies of the burner solution fields; no Sim1D internal cache."""
    return dict(grid=np.array(f.grid),fields={n:np.array(f.flame.values(n),copy=True)
                                             for n in checkpoint_names(f)})

def restore_checkpoint(f,checkpoint):
    np.testing.assert_array_equal(f.grid,checkpoint["grid"])
    if set(checkpoint_names(f))!=set(checkpoint["fields"]):raise RuntimeError("Checkpoint component mismatch")
    for n,v in checkpoint["fields"].items():f.flame.set_values(n,v)
    for n,v in checkpoint["fields"].items():np.testing.assert_array_equal(f.flame.values(n),v)

def recover(case,mechanism,record):
    z,T=case["z_m"],case["T_K"]
    gas,f=initialize(case,mechanism,z,T)
    set_seed(case,gas,f)
    f.max_time_step_count=150
    f.gas.set_multiplier(0.)
    try:
        f.solve(loglevel=0,auto=False,refine_grid=False)
        record(stage="zero_rate",status="pass")
        checkpoint=fixed_checkpoint(f)
        def advance(factor):
            nonlocal checkpoint
            f.gas.set_multiplier(factor)
            try:f.solve(loglevel=0,auto=False,refine_grid=False)
            except ct.CanteraError as err:return str(err)
            checkpoint=fixed_checkpoint(f)
            return None
        def rollback(factor):
            nonlocal gas,f
            # A failed fixed-grid solve cleared Cantera's internal steady-state
            # cache on measured cases. Rebuild the solver and restore our own
            # exact component arrays instead of calling restore_steady_solution.
            f.gas.set_multiplier(1.)
            gas,f=initialize(case,mechanism,z,T)
            f.max_time_step_count=150
            f.gas.set_multiplier(factor)
            restore_checkpoint(f,checkpoint)
        continuation(advance,rollback,record)
    finally:
        f.gas.set_multiplier(1.)
    require_original_rates(f,gas)
    return gas,f

def solve_ladder(case,mechanism,record,previous=None,force_recovery=False):
    z,T=case["z_m"],case["T_K"];validate_profile(z,T,case["burner_T_K"])
    if not force_recovery:
        gas,f=initialize(case,mechanism,z,T)
        if previous is not None:set_seed(case,gas,f,previous)
        f.max_time_step_count=200
        try:
            f.solve(loglevel=0,auto=False,refine_grid=False)
            strategy="warm_domain" if previous is not None else "temperature_aligned"
            record(stage="initial",status="pass",strategy=strategy)
        except ct.CanteraError as err:
            record(stage="initial",status="failed",error=str(err))
            gas,f=recover(case,mechanism,record);strategy="zero_rate_adaptive"
    else:
        gas,f=recover(case,mechanism,record);strategy="zero_rate_adaptive"
    require_original_rates(f,gas)
    f.max_time_step_count=800
    f.flame.set_steady_tolerances(default=(1e-8,1e-13))
    f.flame.set_transient_tolerances(default=(1e-6,1e-12))
    states=[]
    for i,(ratio,slope,curve) in enumerate(GRIDS):
        f.set_refine_criteria(ratio=ratio,slope=slope,curve=curve,prune=0.)
        f.solve(loglevel=0,auto=False)
        require_original_rates(f,gas)
        s=checked_snapshot(f,gas,z,T,case["mdot_kg_m2_s"])
        require_original_rates(f,gas)
        states.append(s)
        record(stage="grid",level=i+1,strategy=strategy,status="pass",grid_points=s["grid_points"],
               mass_flux_residual=s["mass_flux_residual"],composition_residual=s["composition_residual"],
               fixed_temperature_residual_K=s["fixed_temperature_residual_K"])
    return states

def profile_changes(profiles):
    """Each of three domains has legacy coarse, fine, and extra-fine arrays."""
    if len(profiles)!=3 or any(len(p)!=3 for p in profiles):raise ValueError("Require complete 3x3 ladder")
    legacy=[relative_profile_change(p[0],p[1]) for p in profiles]
    fine=[relative_profile_change(p[1],p[2]) for p in profiles]
    domain=[relative_profile_change(profiles[i][2],profiles[j][2]) for i,j in ((0,1),(1,2),(0,2))]
    return dict(legacy_grid_100=legacy[0],legacy_grid_125=legacy[1],legacy_grid_150=legacy[2],
                fine_grid_100=fine[0],fine_grid_125=fine[1],fine_grid_150=fine[2],
                outlet_100_125=domain[0],outlet_125_150=domain[1],outlet_100_150=domain[2],
                grid_gate=bool(max(fine)<=NUMERICAL_CHANGE_LIMIT),
                outlet_gate=bool(max(domain)<=NUMERICAL_CHANGE_LIMIT))

def assess(case,label,mechanism,record):
    previous=None;states=[]
    for factor in DOMAINS:
        def log(**kwargs):record(domain_factor=factor,**kwargs)
        # GRI anchor uses direct, the five D4 timestep failures use zero-rate first.
        force=label=="GRI30" and case["case_id"]!=ANCHOR and factor==1.
        levels=solve_ladder(extended_case(case,factor),mechanism,log,previous,force)
        states.append(levels);previous=levels[-1]
    scores=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        meta=dict(mechanism=label,case_id=case["case_id"],species=name,n=len(rows))
        if name not in states[0][-1]["species_names"]:
            scores.append(dict(**meta,status="unsupported_species"))
            points.extend(dict(mechanism=label,case_id=case["case_id"],**r,status="unsupported_species") for r in rows)
            continue
        z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
        p=[[at_points(s,name,z) for s in levels] for levels in states]
        changes=profile_changes(p)
        err=score_profile(z,m,p[0][1],p[0][2]);err.pop("n");err.pop("grid_gate")
        state="pass" if changes["grid_gate"] and changes["outlet_gate"] else "numerical_gate_failed"
        # Score the original measured-temperature domain only.
        scores.append(dict(**meta,status=state,**err,**changes,**accuracy_diagnostics(name,m,p[0][2])))
        points.extend(dict(mechanism=label,case_id=case["case_id"],**r,status=state,
                           predicted_X=float(a),extended_125_X=float(b),extended_150_X=float(c))
                      for r,a,b,c in zip(rows,p[0][2],p[1][2],p[2][2],strict=True))
    passed=all(r["status"] in ("pass","unsupported_species") for r in scores) and any(r["species"]=="CO" and r["status"]=="pass" for r in scores)
    return dict(mechanism=label,case_id=case["case_id"],status="pass" if passed else "numerical_gate_failed",
                domain_grid_points=[[s["grid_points"] for s in levels] for levels in states]),scores,points
