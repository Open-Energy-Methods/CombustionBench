"""D17 factorial native methane-abstraction response, without fitting."""
import itertools
import numpy as np
from combustion_bench.abstraction_response import FAMILIES,STEPS,LEVELS,target_roster,family_roster,fresh,checked_snapshot,require_original_rates,relative_profile_change,native_metrics,window_integral,directional_rates,profile_metrics

PROTOCOL="D17_native_coupled_abstraction_v1"
ZERO=(0,0,0)
CUBE=tuple(itertools.product((-1,0,1),repeat=3))
MULTI=tuple(v for v in CUBE if sum(x!=0 for x in v)>=2)
CORNERS=((-1,-1,-1),(1,1,1))
PAIRS=((0,1),(0,2),(1,2))
TERMS=PAIRS+((0,1,2),)
GRID=.03
RATE_GRID=.05
REPLAY=.001
CLOSURE=1e-10
RESPONSE_REL=.20
NOISE_REL=.10
FLOOR=1e-4

def key(h,v):
    return f"{int(round(h*100)):02d}__"+''.join({-1:"m",0:"0",1:"p"}[x] for x in v)

def d16_stage(h,v):
    ix=[i for i,x in enumerate(v) if x]
    if not ix:return "baseline"
    if len(ix)!=1:raise ValueError("Not an axis")
    i=ix[0];return f"{FAMILIES[i]}__{'minus' if v[i]<0 else 'plus'}_{int(round(h*100)):02d}"

def projected(v,indices):
    return tuple(x if i in indices else 0 for i,x in enumerate(v))

def multipliers(n,roster,h,v):
    if h not in STEPS or v not in CUBE or set(roster)!=set(FAMILIES):raise ValueError("Invalid factorial state")
    ids=sum([roster[k] for k in FAMILIES],[])
    if len(ids)!=len(set(ids)) or any(i<0 or i>=n for i in ids):raise ValueError("Invalid roster")
    out=np.ones(n)
    for k,x in zip(FAMILIES,v,strict=True):out[roster[k]]=np.exp(h*x)
    return out

def checkpoint(raw):
    names=raw["species"].tolist()
    return dict(grid=raw["z"],fields=dict(velocity=raw["velocity"],T=raw["T"],**dict(zip(names,raw["Y"],strict=True))))

def rate_state(gas,s,pressure,roster,h,v):
    vec=multipliers(gas.n_reactions,roster,h,v);ids=sum([roster[k] for k in FAMILIES],[])
    try:
        for i in ids:gas.set_multiplier(float(vec[i]),i)
        np.testing.assert_array_equal([gas.multiplier(i) for i in range(gas.n_reactions)],vec)
        f=np.empty((len(ids),len(s["grid_m"])));r=np.empty_like(f);corr=0.
        for j,t in enumerate(s["T_K"]):
            raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
            corr=max(corr,float(np.max(abs(norm-raw))))
            if corr>1e-6:raise ValueError("Rate state projection")
            gas.TPX=float(t),float(pressure),norm
            f[:,j]=gas.forward_rates_of_progress[ids];r[:,j]=gas.reverse_rates_of_progress[ids]
        return f,r,corr
    finally:gas.set_multiplier(1.)

def campaign(case,path,axes,rows,level,save,record):
    import cantera as ct
    initial=ct.Solution(path);rgas=ct.Solution(path);roster=target_roster(rows)
    ids=sum([roster[k] for k in FAMILIES],[])
    if family_roster(initial)[-1]!=rows or family_roster(rgas)[-1]!=rows or not all(initial.reaction(i).reversible for i in ids):raise ValueError("Native roster changed")
    grid=axes[STEPS[0],ZERO]["z"];expected_X=np.array([case["composition"].get(n,0.) for n in initial.species_names])
    def solve(gas,f,h,v,stage,start):
        vec=multipliers(gas.n_reactions,roster,h,v);f.gas.set_multiplier(1.)
        for i in ids:f.gas.set_multiplier(float(vec[i]),i)
        f.solve(loglevel=0,auto=False,refine_grid=False)
        s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
        actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
        np.testing.assert_array_equal(actual,vec);np.testing.assert_array_equal(f.grid,grid)
        if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise ValueError("Model changed")
        np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(f.burner.X,expected_X,rtol=1e-12,atol=1e-14)
        qf,qr,corr=rate_state(rgas,s,case["pressure_Pa"],roster,h,v)
        save(level,stage,dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),
              species=np.array(gas.species_names),target_indices=np.array(ids,dtype=int),multipliers=actual,forward=qf,reverse=qr,
              normalization_correction=np.array(corr),log_factors=h*np.array(v),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X),start=np.array(start)))
        record(grid=level,stage=stage,log_factors=(h*np.array(v)).tolist(),status="pass",grid_points=len(f.grid),start=start)
    for h in STEPS:
        for v in MULTI:
            i=next(i for i,x in enumerate(v) if x);axis=projected(v,(i,));start=d16_stage(h,axis)
            gas,f=fresh(case,path,checkpoint(axes[h,axis]))
            try:solve(gas,f,h,v,key(h,v),start)
            finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)
    # Independent second initial axis at wide all-negative/all-positive corner, then recover unity.
    for v in CORNERS:
        h=STEPS[-1];axis=projected(v,(2,));start=d16_stage(h,axis)
        gas,f=fresh(case,path,checkpoint(axes[h,axis]))
        try:
            solve(gas,f,h,v,"alt__"+key(h,v),start)
            solve(gas,f,h,ZERO,"restore__"+key(h,v),"alt__"+key(h,v))
        finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)

def mobius(values,v,indices):
    """Anchored increment on specified active coordinates; all other coordinates zero."""
    out=np.zeros_like(np.asarray(values[ZERO],float))
    for k in range(len(indices)+1):
        for sub in itertools.combinations(indices,k):out+=(-1)**(len(indices)-k)*np.asarray(values[projected(v,sub)],float)
    return out

def anchored(values,v):
    active=tuple(i for i,x in enumerate(v) if x);base=np.asarray(values[ZERO],float)
    axis=sum((mobius(values,v,(i,)) for i in active),np.zeros_like(base))
    pair=sum((mobius(values,v,t) for t in itertools.combinations(active,2)),np.zeros_like(base))
    triple=mobius(values,v,active) if len(active)==3 else np.zeros_like(base)
    actual=np.asarray(values[v],float);additive=base+axis
    return additive,pair,triple,actual-additive,actual-additive-pair-triple

def mixed(values,indices,h,scale):
    """Central mixed derivative at zero, odd in all selected factors."""
    if h not in STEPS or not np.isfinite(scale) or scale<=0:raise ValueError("Invalid derivative scale")
    out=np.zeros_like(np.asarray(values[ZERO],float))
    for signs in itertools.product((-1,1),repeat=len(indices)):
        v=list(ZERO)
        for i,sgn in zip(indices,signs,strict=True):v[i]=sgn
        out+=np.prod(signs)*np.asarray(values[tuple(v)],float)
    return out/((2*h)**len(indices)*scale)

def resolution(fine05,extra05,extra10,replay,order):
    """Mixed-derivative numerical resolution, conservative worst-case vertex noise."""
    a,b,c=np.broadcast_arrays(np.asarray(fine05,float),np.asarray(extra05,float),np.asarray(extra10,float))
    if order not in (2,3) or replay<0 or not np.isfinite(np.r_[a.ravel(),b.ravel(),c.ravel(),replay]).all():raise ValueError("Nonfinite interaction")
    mag=float(np.max(abs(b)));grid=float(np.max(abs(a-b)));step=float(np.max(abs(c-b)))
    # At most 2**order vertices with error replay; denominator (2*h)**order.
    noise=float(replay/STEPS[0]**order);bound=max(FLOOR,grid/RESPONSE_REL,step/RESPONSE_REL,noise/NOISE_REL)
    return dict(magnitude=mag,grid_difference=grid,step_difference=step,replay_noise=noise,required_signal=bound,resolved=mag>bound)
