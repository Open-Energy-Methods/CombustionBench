"""D16 local, native reaction-family flame response; neither calibration nor free flame."""
import numpy as np
from combustion_bench.common_state_ch3 import normalized,validate_state,family_roster,LEVELS
from combustion_bench.family_nested_attribution import bucket
from combustion_bench.c2_pathway_ablation import fresh,profile_metrics
from combustion_bench.burner_numerical_recovery import fixed_checkpoint,require_original_rates
from combustion_bench.burner_profiles import checked_snapshot,relative_profile_change
from combustion_bench.ch3_kinetic_diagnosis import window_integral,directional_rates

PROTOCOL="D16_native_abstraction_response_v1"
FAMILIES=("CH4+H","CH4+OH","CH4+O")
STEPS=(.05,.10)
BRANCHES=((-1,"minus"),(1,"plus"))
STATES=("baseline",)+tuple(f"{family}__{side}_{suffix}" for family in FAMILIES for _,side in BRANCHES for suffix in ("05","10","restored"))
REPLAY=.001
GRID=.03
RATE_GRID=.05
RESPONSE_REL=.20
RESPONSE_FLOOR=1e-4 # normalized derivative, not concentration
RESTORE_REL=.10
RATE_REPLAY=.005

def target_roster(rows):
    by={k:[] for k in FAMILIES}
    for r in rows:
        k=bucket(r["signature"])
        if k in by:by[k].append(int(r["reaction_index"]))
    if any(not ids for ids in by.values()) or len(set(sum(by.values(),[])))!=sum(map(len,by.values())):raise ValueError("Incomplete/disjoint abstraction roster")
    return by

def multiplier(n,ids,log_factor):
    if log_factor not in (0.,-.05,.05,-.10,.10) or len(set(ids))!=len(ids) or any(i>=n or i<0 for i in ids):raise ValueError("Invalid intervention")
    values=np.ones(n);values[ids]=np.exp(log_factor);return values

def native_checkpoint(gas,raw,case):
    """Reconstruct mass fractions and constant-mass-flux velocity from pinned X,T,z."""
    validate_state(raw,case)
    if gas.species_names!=raw["species"].tolist():raise ValueError("Native species mismatch")
    x,correction=normalized(raw["X"]);y=np.empty_like(x);u=np.empty(len(raw["z"]))
    for j,t in enumerate(raw["T"]):
        gas.TPX=float(t),float(case["pressure_Pa"]),x[:,j]
        y[:,j]=gas.Y;u[j]=case["mdot_kg_m2_s"]/gas.density
    return dict(grid=raw["z"],fields=dict(velocity=u,T=raw["T"],**dict(zip(gas.species_names,y,strict=True)))),correction

def rates(rgas,s,pressure,all_ids,ids,log_factor):
    expected=multiplier(rgas.n_reactions,ids,log_factor)
    try:
        for i in ids:rgas.set_multiplier(float(np.exp(log_factor)),i)
        np.testing.assert_array_equal([rgas.multiplier(i) for i in range(rgas.n_reactions)],expected)
        f=np.empty((len(all_ids),len(s["grid_m"])));r=np.empty_like(f);correction=0.
        for j,t in enumerate(s["T_K"]):
            raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
            correction=max(correction,float(np.max(abs(norm-raw))))
            if correction>1e-6:raise ValueError("Rate state projection exceeds threshold")
            rgas.TPX=float(t),float(pressure),norm
            f[:,j]=rgas.forward_rates_of_progress[all_ids];r[:,j]=rgas.reverse_rates_of_progress[all_ids]
        return f,r,correction
    finally:rgas.set_multiplier(1.)

def campaign(case,path,native,roster,level,save,record):
    import cantera as ct
    initial=ct.Solution(path);rgas=ct.Solution(path)
    if family_roster(initial)[-1]!=roster or family_roster(rgas)[-1]!=roster:raise ValueError("Native roster mismatch")
    targets=target_roster(roster);all_ids=sum([targets[k] for k in FAMILIES],[])
    if not all(initial.reaction(i).reversible for i in all_ids):raise ValueError("Target not reversible")
    cp,correction=native_checkpoint(initial,native,case)
    expected_X=np.array([case["composition"].get(n,0.) for n in initial.species_names])
    def solve(gas,f,stage,ids,log_factor):
        expected=multiplier(gas.n_reactions,ids,log_factor)
        f.gas.set_multiplier(1.)
        for i in ids:f.gas.set_multiplier(float(np.exp(log_factor)),i)
        f.solve(loglevel=0,auto=False,refine_grid=False)
        s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
        actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
        np.testing.assert_array_equal(actual,expected)
        np.testing.assert_array_equal(f.grid,cp["grid"])
        if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise ValueError("Model changed")
        np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(f.burner.X,expected_X,rtol=1e-12,atol=1e-14)
        qf,qr,rate_corr=rates(rgas,s,case["pressure_Pa"],all_ids,ids,log_factor)
        save(level,stage,dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),
              species=np.array(gas.species_names),target_indices=np.array(all_ids,dtype=int),multipliers=actual,forward=qf,reverse=qr,
              normalization_correction=np.array(rate_corr),log_factor=np.array(log_factor),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X)))
        record(grid=level,stage=stage,log_factor=log_factor,status="pass",grid_points=len(f.grid))
    gas,f=fresh(case,path,cp)
    try:
        solve(gas,f,"baseline",[],0.)
        base=fixed_checkpoint(f)
    finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)
    for family in FAMILIES:
        ids=targets[family]
        for sign,side in BRANCHES:
            gas,f=fresh(case,path,base)
            try:
                for h,suffix in zip(STEPS,("05","10"),strict=True):solve(gas,f,f"{family}__{side}_{suffix}",ids,sign*h)
                solve(gas,f,f"{family}__{side}_restored",[],0.)
            finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)
    return correction

def stage_info(stage,roster):
    if stage=="baseline":return [],0.
    family,s=stage.split("__");side,suffix=s.split("_")
    if suffix=="restored":return [],0.
    return roster[family],dict(minus=-1,plus=1)[side]*dict(zip(("05","10"),STEPS))[suffix]

def central(plus,minus,h,scale):
    if h not in STEPS or not np.isfinite(scale) or scale<=0:raise ValueError("Invalid sensitivity normalization")
    return (np.asarray(plus,float)-np.asarray(minus,float))/(2*h*scale)

def response_diagnosis(fine05,extra05,extra10,restore,scale=1.):
    """Response-level resolution, distinct from primal-solution acceptance."""
    a,b,c=np.broadcast_arrays(np.asarray(fine05,float),np.asarray(extra05,float),np.asarray(extra10,float))
    if not np.isfinite(np.r_[a.ravel(),b.ravel(),c.ravel(),restore,scale]).all() or restore<0 or scale<=0:raise ValueError("Nonfinite derivative")
    mag=float(np.max(abs(b)));grid=float(np.max(abs(a-b)));step=float(np.max(abs(c-b)))
    # Restoration difference is a normalized state error; convert to derivative-equivalent noise.
    noise=float(restore/STEPS[0]);bound=max(RESPONSE_FLOOR,grid/RESPONSE_REL,step/RESPONSE_REL,noise/RESTORE_REL)
    return dict(response_magnitude=mag,grid_difference=grid,step_difference=step,restoration_noise=noise,required_signal=bound,resolved=mag>bound)

def native_metrics(raw,name,lo,hi):
    i=raw["species"].tolist().index(name);z=raw["z"];x=raw["X"][i]
    zz=np.unique(np.r_[lo,z[(z>lo)&(z<hi)],hi]);v=np.interp(zz,z,x);j=int(np.argmax(v))
    return dict(window_peak_X=float(v[j]),window_peak_z_m=float(zz[j]),window_integral_X_m=float(window_integral(z,x,lo,hi)))
