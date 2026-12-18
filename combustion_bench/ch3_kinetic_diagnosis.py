"""D10 CH3 reaction accounting; no calibration or changed baseline kinetics."""
import json,math
import numpy as np
from combustion_bench.burner_profiles import at_points,relative_profile_change,checked_snapshot
from combustion_bench.burner_condition_continuation import continue_target,refine,ANCHOR,checked
from combustion_bench.burner_mechanism_comparison import initialize
from combustion_bench.burner_numerical_recovery import fixed_checkpoint,restore_checkpoint,require_original_rates

REPLAY_LIMIT=.001
BUDGET_LIMIT=.05
RATE_CLOSURE_LIMIT=1e-9
MULTIPLIER=1.05
TOP=3
SENS_CASE="G2023_P5_H25_PHI12"

def baseline_flame(anchor,case,mechanism,record):
    if case["case_id"]==ANCHOR:
        # Exact D5 direct temperature-aligned anchor initialization.
        gas,f=initialize(case,mechanism,case["z_m"],case["T_K"])
        f.max_time_step_count=200
        f.solve(loglevel=0,auto=False,refine_grid=False)
        require_original_rates(f,gas)
        record(stage="anchor_direct",status="pass")
    else:gas,f=continue_target(anchor,case,mechanism,record)
    states=refine(gas,f,case,record,1.)
    require_original_rates(f,gas)
    return gas,f,states

def signature(r):
    # Reversed representations share an orientation-neutral stoichiometric key.
    # This is a comparison key, NOT equivalence of rates, orders or falloff.
    sides=[tuple(sorted((k,float(v)) for k,v in s.items())) for s in (r.reactants,r.products)]
    return json.dumps(sorted(sides),separators=(",",":"))

def reaction_metadata(gas):
    k=gas.species_index("CH3")
    react=np.asarray(gas.reactant_stoich_coeffs[k],float)
    prod=np.asarray(gas.product_stoich_coeffs[k],float)
    ids=np.flatnonzero((react+prod)>0)
    rows=[]
    for i in ids:
        r=gas.reaction(int(i));tb=getattr(r,"third_body",None)
        rows.append(dict(reaction_index=int(i),equation=r.equation,signature=signature(r),
                         rate_type=type(r.rate).__name__,duplicate=bool(r.duplicate),
                         third_body=getattr(tb,"name","") if tb else "",reactant_CH3=float(react[i]),product_CH3=float(prod[i])))
    if not len(ids):raise ValueError("No CH3 reaction channels")
    return ids,react[ids],prod[ids],rows

def directional_rates(forward,reverse,react,prod):
    f,r=np.asarray(forward,float),np.asarray(reverse,float)
    a,b=np.asarray(react,float)[:,None],np.asarray(prod,float)[:,None]
    if f.shape!=r.shape or f.ndim!=2 or len(a)!=len(b) or len(a)!=len(f) or not np.isfinite(np.r_[f.ravel(),r.ravel()]).all():raise ValueError("Invalid reaction rate arrays")
    # Some published duplicate channels can have signed rates; preserve them
    # for Cantera source closure, and rank using absolute directional activity.
    production=b*f+a*r;destruction=a*f+b*r
    return production,destruction,production-destruction

def collect(gas,state,pressure,ids,react,prod):
    k=gas.species_index("CH3");X=np.asarray(state["X"],float)
    z=np.asarray(state["grid_m"],float);T=np.asarray(state["T_K"],float)
    f=np.empty((len(ids),len(z)));r=np.empty_like(f)
    species=np.empty((3,len(z)));max_correction=0.
    for j in range(len(z)):
        raw=X[:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
        max_correction=max(max_correction,float(np.max(abs(norm-raw))))
        if max_correction>1e-6:raise RuntimeError("Excessive kinetics evaluation state correction")
        gas.TPX=float(T[j]),pressure,norm
        f[:,j]=gas.forward_rates_of_progress[ids];r[:,j]=gas.reverse_rates_of_progress[ids]
        species[:,j]=[gas.creation_rates[k],gas.destruction_rates[k],gas.net_production_rates[k]]
    p,d,n=directional_rates(f,r,react,prod)
    closure=closure_error(p,d,n,species)
    if closure>RATE_CLOSURE_LIMIT:raise RuntimeError("CH3 reaction-source closure failed")
    return dict(z=z,T=T,ch3=X[k],forward=f,reverse=r,species_rates=species,normalization_correction=np.array(max_correction))

def closure_error(p,d,n,species):
    species=np.asarray(species,float)
    expected=np.stack([p.sum(axis=0),d.sum(axis=0),n.sum(axis=0)])
    if species.shape!=expected.shape or not np.isfinite(species).all():raise ValueError("Invalid species rates")
    denom=max(float(np.max(abs(species[:2]))),1e-30)
    return float(np.max(abs(expected-species))/denom)

def window_integral(z,values,lo,hi):
    z=np.asarray(z,float);v=np.asarray(values,float)
    if z.ndim!=1 or len(z)<2 or np.any(np.diff(z)<=0) or not np.isfinite(z).all() or not np.isfinite(v).all() or v.shape[-1]!=len(z) or not z[0]<=lo<hi<=z[-1]:raise ValueError("Invalid integration window")
    nodes=np.r_[lo,z[(z>lo)&(z<hi)],hi]
    flat=v.reshape(-1,len(z))
    interp=np.stack([np.interp(nodes,z,row) for row in flat])
    return np.trapezoid(interp,nodes,axis=-1).reshape(v.shape[:-1])

def summarize_budget(fine,extra,metadata,lo,hi):
    react=np.array([x["reactant_CH3"] for x in metadata]);prod=np.array([x["product_CH3"] for x in metadata])
    p1,d1,n1=directional_rates(fine["forward"],fine["reverse"],react,prod)
    p2,d2,n2=directional_rates(extra["forward"],extra["reverse"],react,prod)
    if len(react)!=len(p1) or len(react)!=len(p2):raise ValueError("Reaction roster mismatch")
    closure=max(closure_error(p1,d1,n1,fine["species_rates"]),closure_error(p2,d2,n2,extra["species_rates"]))
    correction=max(float(fine["normalization_correction"]),float(extra["normalization_correction"]))
    if closure>RATE_CLOSURE_LIMIT or not np.isfinite(correction) or not 0<=correction<=1e-6:raise ValueError("Rate closure or state identity failed")
    result=[];summary=[]
    for scope,a,b in (("original_domain",float(extra["z"][0]),float(extra["z"][-1])),("measured_CH3_window",lo,hi)):
        F=np.stack([window_integral(fine["z"],v,a,b) for v in (p1,d1,n1)])
        E=np.stack([window_integral(extra["z"],v,a,b) for v in (p2,d2,n2)])
        Ft=F.sum(axis=1);Et=E.sum(axis=1)
        scale=max(float(np.max(abs(Ft[:2]))),float(np.max(abs(Et[:2]))),1e-30)
        grid=max(float(np.max(abs(Ft-Et))),float(np.max(abs(F-E))))/scale
        activity=window_integral(extra["z"],abs(p2)+abs(d2),a,b)
        total=float(activity.sum())
        if total<=0:raise ValueError("No integrated CH3 reaction activity")
        summary.append(dict(scope=scope,z_lo_m=a,z_hi_m=b,creation_kmol_m2_s=float(Et[0]),destruction_kmol_m2_s=float(Et[1]),net_kmol_m2_s=float(Et[2]),absolute_directional_activity_kmol_m2_s=total,signed_rate_channels=int(np.count_nonzero(np.any((extra["forward"]<0)|(extra["reverse"]<0),axis=1))),rate_closure=closure,normalization_correction=correction,budget_grid_change=grid,budget_gate=bool(grid<=BUDGET_LIMIT)))
        for i,x in enumerate(metadata):
            result.append(dict(**x,scope=scope,production_kmol_m2_s=float(E[0,i]),destruction_kmol_m2_s=float(E[1,i]),net_kmol_m2_s=float(E[2,i]),
                               absolute_activity_kmol_m2_s=float(activity[i]),gross_share=float(activity[i]/total),fine_extra_change_over_total=float(np.max(abs(F[:,i]-E[:,i])))/scale))
    return summary,result

def selected_channels(rows):
    chosen=sorted((r for r in rows if r["scope"]=="measured_CH3_window"),key=lambda r:(-r["gross_share"],r["reaction_index"]))
    return chosen[:TOP]

def objective(z,values,lo,hi,peak_z):
    values=np.asarray(values,float)
    peak=float(np.interp(peak_z,z,values));area=float(window_integral(z,values,lo,hi))
    if min(peak,area)<=0 or not np.isfinite([peak,area]).all():raise ValueError("Nonpositive sensitivity objective")
    return dict(fixed_sample_peak_X=peak,window_integral_X_m=area)

def central_log_sensitivity(low,high):
    if not 0<low or not 0<high or not np.isfinite([low,high]).all():raise ValueError("Invalid objective")
    return float((np.log(high)-np.log(low))/(2*np.log(MULTIPLIER)))

def fixed_perturbation(case,path,checkpoint,index,multiplier):
    """Fresh solver for each perturbation; exact mesh and original boundary data."""
    import cantera as ct
    if multiplier not in (1.,MULTIPLIER,1./MULTIPLIER):raise ValueError("Unregistered multiplier")
    gas=ct.Solution(path);gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    f=ct.BurnerFlame(gas,grid=checkpoint["grid"]);f.burner.mdot=case["mdot_kg_m2_s"]
    f.burner.T=case["burner_T_K"];f.burner.X=gas.X.copy()
    f.set_initial_guess();f.transport_model="mixture-averaged";f.soret_enabled=False
    f.flame.set_fixed_temp_profile(np.asarray(case["z_m"])/case["z_m"][-1],case["T_K"]);f.energy_enabled=False
    restore_checkpoint(f,checkpoint)
    f.flame.set_steady_tolerances(default=(1e-8,1e-13));f.flame.set_transient_tolerances(default=(1e-6,1e-12));f.max_time_step_count=800
    try:
        if index is not None:f.gas.set_multiplier(multiplier,int(index))
        f.solve(loglevel=0,auto=False,refine_grid=False)
        np.testing.assert_array_equal(f.grid,checkpoint["grid"])
        if any(f.gas.multiplier(i)!=(multiplier if i==index else 1.) for i in range(gas.n_reactions)):raise RuntimeError("Perturbation multiplier mismatch")
        if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise RuntimeError("Perturbation model mismatch")
        expected=np.array([case["composition"].get(n,0.) for n in gas.species_names])
        np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(f.burner.X,expected,rtol=1e-12,atol=1e-14)
        result=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
        np.testing.assert_array_equal(f.grid,checkpoint["grid"])
        return result
    finally:
        f.gas.set_multiplier(1.)
        require_original_rates(f,gas)
