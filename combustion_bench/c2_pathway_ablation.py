"""D11 counterfactual on *native* reversible methyl recombination, not calibration."""
import numpy as np
from combustion_bench.ch3_kinetic_diagnosis import signature,window_integral,directional_rates
from combustion_bench.burner_condition_continuation import ANCHOR,continue_target,refine
from combustion_bench.burner_mechanism_comparison import initialize
from combustion_bench.burner_numerical_recovery import fixed_checkpoint,restore_checkpoint,require_original_rates
from combustion_bench.burner_profiles import checked_snapshot,relative_profile_change

PROTOCOL="D11_methyl_recombination_ablation_v1"
TARGET='[[["C2H6",1.0]],[["CH3",2.0]]]'
STAGES=(("baseline",1.),("down_05",.5),("down_01",.1),("zero",0.),("up_01",.1),("up_05",.5),("restored",1.))
GRIDS=("fine","extra")
REPLAY=.001
GRID=.03
RATE_REPLAY=.005

def targets(gas):
    return [int(i) for i in range(gas.n_reactions) if signature(gas.reaction(i))==TARGET]

def initial_checkpoints(anchor,case,path,record):
    # Same original-domain D10 initialization and ladder, retain both checkpoints.
    if case["case_id"]==ANCHOR:
        gas,f=initialize(case,path,case["z_m"],case["T_K"])
        f.max_time_step_count=200
        f.solve(loglevel=0,auto=False,refine_grid=False)
        require_original_rates(f,gas)
        record(stage="anchor_direct",status="pass")
    else:gas,f=continue_target(anchor,case,path,record)
    checkpoints=[]
    def capture(**r):
        if r.get("stage")=="grid" and r.get("level",0)>=2:checkpoints.append(fixed_checkpoint(f))
        record(**r)
    states=refine(gas,f,case,capture,1.)
    require_original_rates(f,gas)
    if len(checkpoints)!=2:raise RuntimeError("Missing native grid checkpoints")
    return gas,checkpoints,states[-2:]

def multiplier_vector(n,ids,factor):
    if factor not in {v for _,v in STAGES} or len(set(ids))!=len(ids) or any(i<0 or i>=n for i in ids):raise ValueError("Invalid intervention")
    result=np.ones(n);result[ids]=factor;return result

def fresh(case,path,cp):
    import cantera as ct
    gas=ct.Solution(path);gas.TPX=case["burner_T_K"],case["pressure_Pa"],case["composition"]
    f=ct.BurnerFlame(gas,grid=cp["grid"]);f.burner.mdot=case["mdot_kg_m2_s"]
    f.burner.T=case["burner_T_K"];f.burner.X=gas.X.copy()
    f.set_initial_guess();f.transport_model="mixture-averaged";f.soret_enabled=False
    f.flame.set_fixed_temp_profile(np.asarray(case["z_m"])/case["z_m"][-1],case["T_K"]);f.energy_enabled=False
    restore_checkpoint(f,cp)
    f.flame.set_steady_tolerances(default=(1e-8,1e-13));f.flame.set_transient_tolerances(default=(1e-6,1e-12));f.max_time_step_count=800
    return gas,f

def state_rates(rgas,s,pressure,ids,factor):
    """Use a separate kinetics evaluator; never mutate the flame's gas."""
    expected=multiplier_vector(rgas.n_reactions,ids,factor)
    try:
        for i in ids:rgas.set_multiplier(factor,i)
        np.testing.assert_array_equal([rgas.multiplier(i) for i in range(rgas.n_reactions)],expected)
        f=np.empty((len(ids),len(s["grid_m"])));r=np.empty_like(f);correction=0.
        for j,t in enumerate(s["T_K"]):
            raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
            correction=max(correction,float(np.max(abs(norm-raw))))
            if correction>1e-6:raise RuntimeError("Rate state projection exceeds threshold")
            rgas.TPX=t,pressure,norm
            f[:,j]=rgas.forward_rates_of_progress[ids];r[:,j]=rgas.reverse_rates_of_progress[ids]
        return f,r,correction
    finally:
        rgas.set_multiplier(1.)

def ladder(case,path,cp,ids,level,save,record):
    import cantera as ct
    gas,f=fresh(case,path,cp);rgas=ct.Solution(path)
    if targets(gas)!=ids or targets(rgas)!=ids or not ids:raise ValueError("Native target roster mismatch")
    expected_X=np.array([case["composition"].get(n,0.) for n in gas.species_names])
    try:
        for stage,factor in STAGES:
            for i in ids:f.gas.set_multiplier(factor,i)
            try:
                f.solve(loglevel=0,auto=False,refine_grid=False)
                s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
                expected=multiplier_vector(gas.n_reactions,ids,factor)
                actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
                np.testing.assert_array_equal(actual,expected)
                np.testing.assert_array_equal(f.grid,cp["grid"])
                if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise RuntimeError("Model changed")
                np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
                np.testing.assert_allclose(f.burner.X,expected_X,rtol=1e-12,atol=1e-14)
                qf,qr,correction=state_rates(rgas,s,case["pressure_Pa"],ids,factor)
                save(level,stage,dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),
                       species=np.array(gas.species_names),target_indices=np.array(ids,dtype=int),multipliers=actual,forward=qf,reverse=qr,
                       normalization_correction=np.array(correction),factor=np.array(factor),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X)))
                record(stage=stage,grid=level,factor=factor,status="pass",grid_points=len(f.grid))
            except Exception as e:
                record(stage=stage,grid=level,factor=factor,status="failed",error=str(e));raise
    finally:
        f.gas.set_multiplier(1.);require_original_rates(f,gas)

def rate_budget(raw,coeff,lo,hi):
    a,b=coeff
    p,d,n=directional_rates(raw["forward"],raw["reverse"],a,b)
    return np.array([window_integral(raw["z"],v.sum(axis=0),lo,hi) for v in (p,d,n)])

def profile_metrics(measured,base,current,other=None):
    m,b,c=map(lambda v:np.asarray(v,float),(measured,base,current))
    if m.ndim!=1 or not len(m) or b.shape!=m.shape or c.shape!=m.shape or np.min(m)<0 or not np.isfinite(np.r_[m,b,c]).all():raise ValueError("Invalid matched profile")
    peak=float(np.max(m))
    if peak<=1e-12:raise ValueError("Nonpositive measured peak")
    rms=lambda v:float(np.sqrt(np.mean(v*v)))
    out=dict(measured_peak_X=peak,baseline_peak_X=float(b.max()),predicted_peak_X=float(c.max()),peak_ratio_to_baseline=float(c.max()/b.max()) if b.max()>1e-12 else None,
             baseline_nrmse=rms(b-m)/peak,nrmse=rms(c-m)/peak,profile_change=relative_profile_change(b,c),baseline_bias_X=float(np.mean(b-m)),bias_X=float(np.mean(c-m)))
    if other is not None:
        o=np.asarray(other,float)
        if o.shape!=m.shape or not np.isfinite(o).all():raise ValueError("Invalid RMech2 comparison")
        basegap=rms(b-o);gap=rms(c-o)
        out.update(rmech2_baseline_gap_X=basegap,rmech2_gap_X=gap,rmech2_gap_closed=1.-gap/basegap if basegap>1e-12 else None)
    return out
