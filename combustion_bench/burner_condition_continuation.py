"""D6 full-rate operating-condition continuation on fixed-temperature burner flames.

Intermediate states are only numerical starting points, not experiments.
No reaction multiplier is changed at any point in this protocol.
"""
import numpy as np
import cantera as ct
from combustion_bench.burner_profiles import (
    validate_profile,checked_snapshot,at_points,score_profile,accuracy_diagnostics,
)
from combustion_bench.burner_mechanism_comparison import initialize,PILOT_CASES
from combustion_bench.burner_numerical_recovery import (
    ANCHOR,GRIDS,DOMAINS,extended_case,profile_changes,require_original_rates,
)
TARGETS=tuple(c for c in PILOT_CASES if c!=ANCHOR)
MAX_TRIALS=28
MIN_STEP=.005

def condition(anchor,target,alpha):
    """Piecewise-linear thermal profile blend in normalized burner coordinates."""
    if not np.isfinite(alpha) or not 0<=alpha<=1:raise ValueError("Invalid path fraction")
    for x in (anchor,target):
        validate_profile(x["z_m"],x["T_K"],x["burner_T_K"])
        if x["pressure_Pa"]<=0 or x["mdot_kg_m2_s"]<=0:raise ValueError("Invalid case")
    if set(anchor["composition"])!=set(target["composition"]):raise ValueError("Inlet species mismatch")
    # Final target uses the exact measured input arrays, not reconstructed knots.
    # No intermediate dictionary contains measured species.
    if alpha in (0.,1.):
        x=anchor if alpha==0 else target
        return {k:x[k] for k in ("case_id","z_m","T_K","burner_T_K","pressure_Pa","mdot_kg_m2_s","composition")}
    za=np.asarray(anchor["z_m"]);zt=np.asarray(target["z_m"])
    sa=za/za[-1];st=zt/zt[-1];s=grid_with_knots([0.,1.],np.r_[sa,st])
    L=(1-alpha)*za[-1]+alpha*zt[-1]
    T=(1-alpha)*np.interp(s,sa,anchor["T_K"])+alpha*np.interp(s,st,target["T_K"])
    comp={k:(1-alpha)*anchor["composition"][k]+alpha*target["composition"][k] for k in anchor["composition"]}
    pressure=float(np.exp((1-alpha)*np.log(anchor["pressure_Pa"])+alpha*np.log(target["pressure_Pa"])))
    return dict(case_id="numerical_condition_path",z_m=s*L,T_K=T,burner_T_K=float(T[0]),
                pressure_Pa=pressure,mdot_kg_m2_s=(1-alpha)*anchor["mdot_kg_m2_s"]+alpha*target["mdot_kg_m2_s"],
                composition=comp)

def adaptive_path(initial,trial,log,max_trials=MAX_TRIALS):
    """Each trial creates a new solver, so failure cannot overwrite the accepted seed."""
    alpha=0.;step=.125;accepted=initial
    for _ in range(max_trials):
        goal=min(1.,alpha+step)
        state,error=trial(accepted,goal)
        ok=state is not None
        log(stage="condition_trial",from_fraction=alpha,to_fraction=goal,status="pass" if ok else "failed",error=error)
        if ok:
            accepted=state;alpha=goal
            if alpha==1.:return accepted
            step=min(.25,step*1.5)
        else:
            step*=.5
            if step<MIN_STEP:break
    raise RuntimeError(f"Operating-condition continuation exhausted at fraction {alpha:.8g}")

def grid_with_knots(knots,extras):
    """Keep every measured temperature knot, omitting only near-duplicate seed nodes."""
    z=np.asarray(knots,dtype=float);chosen=list(z)
    for x in sorted(np.asarray(extras,dtype=float)):
        if 0.<x<z[-1] and np.min(np.abs(np.asarray(chosen)-x))>1e-12:chosen.append(float(x))
    return np.array(sorted(chosen))

def seed_solver(case,mechanism,previous,mode):
    """Fresh, full-rate solver with computed seed mapped onto current domain."""
    z=np.asarray(case["z_m"]);T=np.asarray(case["T_K"]);validate_profile(z,T,case["burner_T_K"])
    gas=ct.Solution(mechanism)
    if list(gas.species_names)!=previous["species_names"]:raise ValueError("Seed mechanism mismatch")
    if np.min(T)<gas.min_temp or np.max(T)>gas.max_temp:raise RuntimeError("Temperature outside mechanism domain")
    before=np.asarray(previous["grid_m"])
    if mode=="normalized":
        mapped=before/before[-1]*z[-1]
    elif mode=="physical":
        if before[-1]>z[-1]+1e-12:raise ValueError("Outlet seed must not truncate an earlier domain")
        mapped=before
    else:raise ValueError("Unknown seed mapping")
    grid=grid_with_knots(z,np.r_[np.linspace(0,z[-1],31),mapped])
    tg=np.interp(grid,z,T)
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    f=ct.BurnerFlame(gas,grid=grid)
    f.burner.mdot=case["mdot_kg_m2_s"];f.burner.T=case["burner_T_K"];f.burner.X=gas.X.copy()
    f.set_initial_guess()
    f.transport_model="mixture-averaged";f.soret_enabled=False
    f.flame.set_fixed_temp_profile(z/z[-1],T);f.energy_enabled=False
    X=np.array([np.interp(grid,mapped,x) for x in previous["X"]])
    Y=np.empty_like(X);u=[]
    for j,t in enumerate(tg):
        # Gas normalization here is only for a new initial guess; scored fields
        # are checked directly using the unchanged D3 numerical gates.
        gas.TPX=float(t),case["pressure_Pa"],np.maximum(X[:,j],0.)
        Y[:,j]=gas.Y;u.append(case["mdot_kg_m2_s"]/gas.density)
    gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    f.flame.set_values("T",tg);f.flame.set_values("velocity",np.array(u))
    for k,name in enumerate(gas.species_names):f.flame.set_values(name,Y[k])
    f.flame.set_steady_tolerances(default=(1e-6,1e-11))
    f.flame.set_transient_tolerances(default=(1e-5,1e-10))
    f.max_time_step_count=200
    require_original_rates(f,gas)
    return gas,f

def checked(f,gas,case):
    require_original_rates(f,gas)
    expected=np.array([case["composition"].get(n,0.) for n in gas.species_names])
    np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],
                               [case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
    np.testing.assert_allclose(f.burner.X,expected,rtol=1e-12,atol=1e-14)
    s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
    require_original_rates(f,gas)
    return s

def refine(gas,f,case,record,domain_factor):
    f.max_time_step_count=800
    f.flame.set_steady_tolerances(default=(1e-8,1e-13))
    f.flame.set_transient_tolerances(default=(1e-6,1e-12))
    states=[]
    for i,(ratio,slope,curve) in enumerate(GRIDS):
        f.set_refine_criteria(ratio=ratio,slope=slope,curve=curve,prune=0.)
        f.solve(loglevel=0,auto=False)
        s=checked(f,gas,case);states.append(s)
        record(stage="grid",domain_factor=domain_factor,level=i+1,status="pass",grid_points=s["grid_points"],
               mass_flux_residual=s["mass_flux_residual"],composition_residual=s["composition_residual"],
               fixed_temperature_residual_K=s["fixed_temperature_residual_K"])
    return states

def start_anchor(anchor,mechanism,record):
    gas,f=initialize(anchor,mechanism,anchor["z_m"],anchor["T_K"])
    f.max_time_step_count=200
    f.solve(loglevel=0,auto=False,refine_grid=False)
    require_original_rates(f,gas)
    f.flame.set_steady_tolerances(default=(1e-8,1e-13))
    f.flame.set_transient_tolerances(default=(1e-6,1e-12))
    f.set_refine_criteria(ratio=3.,slope=.1,curve=.2,prune=0.)
    f.solve(loglevel=0,auto=False)
    s=checked(f,gas,anchor)
    record(stage="anchor",status="pass",grid_points=s["grid_points"],anchor=anchor["case_id"])
    return s

def continue_target(anchor,target,mechanism,record):
    initial=start_anchor(anchor,mechanism,record)
    def trial(previous,alpha):
        case=condition(anchor,target,alpha)
        record(stage="condition_inputs",fraction=alpha,pressure_Pa=case["pressure_Pa"],
               mdot_kg_m2_s=case["mdot_kg_m2_s"],composition=case["composition"],length_m=float(case["z_m"][-1]),
               max_temperature_K=float(np.max(case["T_K"])))
        try:
            gas,f=seed_solver(case,mechanism,previous[0],"normalized")
            f.solve(loglevel=0,auto=False,refine_grid=False)
            s=checked(f,gas,case)
            record(stage="condition_solution",fraction=alpha,grid_points=s["grid_points"],
                   mass_flux_residual=s["mass_flux_residual"],composition_residual=s["composition_residual"],
                   fixed_temperature_residual_K=s["fixed_temperature_residual_K"],status="pass")
            return (s,gas,f),None
        except (ct.CanteraError,RuntimeError) as err:
            return None,str(err)
    # The returned solver belongs to alpha=1 exactly.
    _,gas,f=adaptive_path((initial,None,None),trial,record)
    return gas,f

def assess(anchor,case,mechanism,record):
    gas,f=continue_target(anchor,case,mechanism,record)
    states=[refine(gas,f,case,record,1.)]
    for factor in DOMAINS[1:]:
        ext=extended_case(case,factor)
        gas,f=seed_solver(ext,mechanism,states[-1][0],"physical")
        f.solve(loglevel=0,auto=False,refine_grid=False)
        checked(f,gas,ext)
        states.append(refine(gas,f,ext,record,factor))
    scores=[];points=[]
    for name in sorted({r["species"] for r in case["observations"]}):
        rows=sorted((r for r in case["observations"] if r["species"]==name),key=lambda r:r["z_m"])
        meta=dict(mechanism="GRI30",case_id=case["case_id"],species=name,n=len(rows))
        if name not in states[0][-1]["species_names"]:
            scores.append(dict(**meta,status="unsupported_species"))
            points.extend(dict(mechanism="GRI30",case_id=case["case_id"],**r,status="unsupported_species") for r in rows)
            continue
        z=[r["z_m"] for r in rows];m=[r["measured_X"] for r in rows]
        p=[[at_points(s,name,z) for s in levels] for levels in states]
        changes=profile_changes(p)
        err=score_profile(z,m,p[0][1],p[0][2]);err.pop("n");err.pop("grid_gate")
        state="pass" if changes["grid_gate"] and changes["outlet_gate"] else "numerical_gate_failed"
        scores.append(dict(**meta,status=state,**err,**changes,**accuracy_diagnostics(name,m,p[0][2])))
        points.extend(dict(mechanism="GRI30",case_id=case["case_id"],**r,status=state,
                           predicted_X=float(a),extended_125_X=float(b),extended_150_X=float(c))
                      for r,a,b,c in zip(rows,p[0][2],p[1][2],p[2][2],strict=True))
    passed=all(r["status"] in ("pass","unsupported_species") for r in scores) and any(r["species"]=="CO" and r["status"]=="pass" for r in scores)
    return dict(mechanism="GRI30",case_id=case["case_id"],status="pass" if passed else "numerical_gate_failed",
                domain_grid_points=[[s["grid_points"] for s in levels] for levels in states]),scores,points
