"""D19 finite native two-methyl pathway removal in donor mechanisms only."""
import itertools
import numpy as np
from combustion_bench.methyl_sink_response import (partition,PARTITION,LEVELS,GRID,RATE_GRID,REPLAY,RATE_CLOSURE_LIMIT,
    family_roster,fresh,require_original_rates,checked_snapshot,relative_profile_change,
    native_metrics,profile_metrics,directional_rates,closure_error,budget_array)
from combustion_bench.coupled_abstraction import checkpoint

PROTOCOL="D19_native_two_methyl_removal_v1"
TARGETS=("2CH3_assoc_C2H6","2CH3_other")
FACTORS=(1.,float(np.exp(-.10)),.5,.25,0.)
BASE=(0,0);N=len(FACTORS);END=N-1
CUBE=tuple(itertools.product(range(N),repeat=2))
INHERITED={BASE:"baseline",(1,0):TARGETS[0]+"__minus_10",(0,1):TARGETS[1]+"__minus_10"}
CORNERS=((END,0),(0,END),(END,END))
# Each row starts at the association-only axis; other removal advances within it.
def key(v):return f"a{v[0]}_b{v[1]}"
def parent(v):
    i,j=v
    if j:return i,j-1
    if i:return i-1,0
    raise ValueError("No parent for baseline")
def control_plan():
    """Alternative full-other-first endpoint path and gradual recovery of three corners."""
    alt=[("alt__"+key((i,END)),(i,END),key((0,END)) if i==1 else "alt__"+key((i-1,END))) for i in range(1,N)]
    restore=[]
    for c in CORNERS:
        last=key(c) if c!=(END,END) else "alt__"+key(c)
        for t in range(END-1,-1,-1):
            v=tuple(t if x==END else 0 for x in c)
            name="restore__"+key(c)+"__"+key(v)
            restore.append((name,v,last));last=name
    return tuple(alt+restore)
def new_plan():
    return tuple((key(v),v,key(parent(v))) for v in CUBE if v not in INHERITED)+control_plan()
def factors(v):
    if v not in CUBE:raise ValueError("Invalid vertex")
    return np.array([FACTORS[i] for i in v],float)
def vector(n,by,v):
    if not all(by[k] for k in TARGETS):raise ValueError("Absent target; no intervention")
    ids=sum([by[k] for k in TARGETS],[])
    if len(set(ids))!=len(ids) or any(i>=n or i<0 for i in ids):raise ValueError("Invalid target set")
    x=np.ones(n)
    for k,f in zip(TARGETS,factors(v),strict=True):x[by[k]]=f
    return x
def rates(rgas,s,pressure,rows,by,v):
    vec=vector(rgas.n_reactions,by,v);idx=[r["reaction_index"] for r in rows];ids=sum([by[k] for k in TARGETS],[])
    try:
        for i in ids:rgas.set_multiplier(float(vec[i]),i)
        np.testing.assert_array_equal([rgas.multiplier(i) for i in range(rgas.n_reactions)],vec)
        f=np.empty((len(idx),len(s["grid_m"])));r=np.empty_like(f);tot=np.empty((3,f.shape[1]));corr=0.
        k=rgas.species_index("CH3")
        for j,t in enumerate(s["T_K"]):
            raw=s["X"][:,j];norm=np.maximum(raw,0.);norm/=norm.sum()
            corr=max(corr,float(np.max(abs(norm-raw))))
            if corr>1e-6:raise ValueError("Rate state projection gate")
            rgas.TPX=float(t),float(pressure),norm
            f[:,j]=rgas.forward_rates_of_progress[idx];r[:,j]=rgas.reverse_rates_of_progress[idx]
            tot[:,j]=[rgas.creation_rates[k],rgas.destruction_rates[k],rgas.net_production_rates[k]]
        p,d,n=directional_rates(f,r,[q["reactant_CH3"] for q in rows],[q["product_CH3"] for q in rows])
        if closure_error(p,d,n,tot)>RATE_CLOSURE_LIMIT:raise ValueError("Independent CH3 source closure")
        return f,r,tot,corr
    finally:rgas.set_multiplier(1.)

def campaign(case,path,axes,rows,level,save,record):
    import cantera as ct
    initial=ct.Solution(path);rgas=ct.Solution(path);by=partition(rows);ids=sum([by[k] for k in TARGETS],[])
    if family_roster(initial)[-1]!=rows or family_roster(rgas)[-1]!=rows:raise ValueError("Native roster changed")
    grid=axes[BASE]["z"];expected_X=np.array([case["composition"].get(n,0.) for n in initial.species_names])
    states={key(v):raw for v,raw in axes.items()}
    for stage,v,start in new_plan():
        gas,f=fresh(case,path,checkpoint(states[start]))
        try:
            expected=vector(gas.n_reactions,by,v)
            f.gas.set_multiplier(1.)
            for i in ids:f.gas.set_multiplier(float(expected[i]),i)
            f.solve(loglevel=0,auto=False,refine_grid=False)
            s=checked_snapshot(f,gas,case["z_m"],case["T_K"],case["mdot_kg_m2_s"])
            actual=np.array([f.gas.multiplier(i) for i in range(gas.n_reactions)])
            np.testing.assert_array_equal(actual,expected);np.testing.assert_array_equal(f.grid,grid)
            if f.transport_model!="mixture-averaged" or f.soret_enabled or f.energy_enabled:raise ValueError("Model changed")
            np.testing.assert_allclose([f.P,f.burner.mdot,f.burner.T],[case["pressure_Pa"],case["mdot_kg_m2_s"],case["burner_T_K"]],rtol=1e-12,atol=1e-12)
            np.testing.assert_allclose(f.burner.X,expected_X,rtol=1e-12,atol=1e-14)
            qf,qr,tot,corr=rates(rgas,s,case["pressure_Pa"],rows,by,v)
            raw=dict(z=s["grid_m"],T=s["T_K"],X=s["X"],Y=np.asarray(f.Y),velocity=np.asarray(f.velocity),density=np.asarray(f.density),
              species=np.array(gas.species_names),reaction_indices=np.array([r["reaction_index"] for r in rows],dtype=int),multipliers=actual,forward=qf,reverse=qr,species_rates=tot,
              normalization_correction=np.array(corr),factors=factors(v),boundary=np.array([f.P,f.burner.mdot,f.burner.T]),inlet_X=np.asarray(f.burner.X),start=np.array(start))
            save(level,stage,raw);record(grid=level,stage=stage,factors=factors(v).tolist(),start=start,status="pass",grid_points=len(f.grid))
            # Keep only state variables needed for subsequent warm starts.
            states[stage]={k:raw[k] for k in ("z","T","Y","velocity","species")}
        finally:f.gas.set_multiplier(1.);require_original_rates(f,gas)

def validate(raw,base,case,rows,n,v,start):
    z,T,X,Y,names=[raw[k] for k in ("z","T","X","Y","species")]
    if not np.array_equal(z,base["z"]) or not np.array_equal(names,base["species"]) or X.shape!=(len(names),len(z)) or Y.shape!=X.shape or T.shape!=z.shape or not all(np.isfinite(a).all() for a in (z,T,X,Y)):raise ValueError("Native state invalid")
    temp=float(np.max(abs(T-np.interp(z,case["z_m"],case["T_K"]))))
    u,rho=raw["velocity"],raw["density"]
    if u.shape!=z.shape or rho.shape!=z.shape or not np.isfinite(u).all() or not np.isfinite(rho).all() or np.min(rho)<=0:raise ValueError("Flow invalid")
    mass=float(np.max(abs(u*rho-case["mdot_kg_m2_s"]))/case["mdot_kg_m2_s"]);close=float(max(np.max(abs(X.sum(axis=0)-1.)),np.max(abs(Y.sum(axis=0)-1.))))
    if temp>1 or mass>1e-4 or close>1e-6 or np.min(Y)<-1e-8:raise ValueError("Raw state gate")
    if not np.array_equal(raw["boundary"],base["boundary"]) or not np.array_equal(raw["inlet_X"],base["inlet_X"]):raise ValueError("Boundary mismatch")
    by=partition(rows);idx=[q["reaction_index"] for q in rows];expected=vector(n,by,v)
    if not np.array_equal(raw["reaction_indices"],idx) or not np.array_equal(raw["factors"],factors(v)) or not np.array_equal(raw["multipliers"],expected) or str(raw["start"])!=start:raise ValueError("Intervention or continuation identity mismatch")
    p,d,total=directional_rates(raw["forward"],raw["reverse"],[q["reactant_CH3"] for q in rows],[q["product_CH3"] for q in rows])
    if p.shape!=(len(rows),len(z)):raise ValueError("Rate size")
    err=closure_error(p,d,total,raw["species_rates"]);corr=float(raw["normalization_correction"])
    if err>RATE_CLOSURE_LIMIT or not 0<=corr<=1e-6:raise ValueError("Rate closure/projection gate")
    zero=[j for j,i in enumerate(idx) if expected[i]==0.]
    if zero and (np.any(raw["forward"][zero]!=0.) or np.any(raw["reverse"][zero]!=0.)):raise ValueError("Nonzero disabled reaction rate")
    return dict(mass_residual=mass,composition_residual=close,fixed_temperature_residual_K=temp,rate_state_correction=corr,source_closure=err)

def additive(values,v):
    b=np.asarray(values[BASE],float);a0=np.asarray(values[v[0],0],float);b0=np.asarray(values[0,v[1]],float)
    pred=a0+b0-b
    return pred,np.asarray(values[v],float)-pred

def finite_resolution(fine,extra,control,scale):
    if not np.isfinite(scale) or scale<=0:raise ValueError("Invalid scale")
    f,e=np.asarray(fine,float)/scale,np.asarray(extra,float)/scale
    mag=float(np.max(abs(e)));grid=float(np.max(abs(f-e)));bound=max(1e-4,5*grid,10*control)
    return dict(interaction_magnitude=mag,grid_difference=grid,required_signal=bound,resolved=mag>bound)
