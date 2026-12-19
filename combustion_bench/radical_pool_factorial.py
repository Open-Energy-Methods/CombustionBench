"""D13: exact factorial substitution of D12 common projected mole fractions.

A numerical attribution of chemical source, not a flame solution or causal
attribution of measured concentration. AR balances exclusively; element ratios
of hybrid mixtures are not held fixed.
"""
from math import factorial
import numpy as np
from combustion_bench.common_state_ch3 import aligned
from combustion_bench.ch3_kinetic_diagnosis import window_integral

PROTOCOL = "D13_radical_pool_factorial_v1"
GROUPS = ("H", "O", "OH", "CH3", "other")
TARGETS = GROUPS[:4]
RATES = ("creation", "destruction", "net")
BALANCE = "AR"
N = 1 << len(GROUPS)
ENDPOINT = 1e-8
GRID = .05
CLOSURE = 1e-9

def projected_endpoints(raw, case):
    a,b=({k:raw[f"{p}_{k}"] for k in ("z","T","X","species")} for p in ("a","b"))
    z,common,omitted,corr,native_T,T,inputs=aligned(a,b,case)
    for k,value in (("z",z),("common",common),("omitted",omitted),("normalization_correction",corr),("common_T",T),("native_T",native_T)):
        if not np.array_equal(raw[k],value):
            raise ValueError(f"D12 projection identity mismatch: {k}")
    names=a["species"].tolist()
    ids=[names.index(s) for s in common]
    return z,T,common,inputs[2][2][ids],inputs[3][2][ids]

def vertices(a,b,names):
    """Mask bit j uses endpoint B for group j, A otherwise; AR closes exactly."""
    names=list(names);a,b=np.asarray(a,float),np.asarray(b,float)
    if a.ndim!=2 or a.shape!=b.shape or a.shape[0]!=len(names) or len(set(names))!=len(names) or not set(TARGETS+(BALANCE,))<=set(names):
        raise ValueError("Invalid common species roster or endpoint shape")
    for x in (a,b):
        if not np.isfinite(x).all() or np.min(x)<0 or not np.allclose(x.sum(axis=0),1.,rtol=0,atol=1e-12):
            raise ValueError("Invalid normalized endpoint")
    ar=names.index(BALANCE)
    groups=[[names.index(n)] for n in TARGETS]+[[i for i,n in enumerate(names) if n not in TARGETS+(BALANCE,)]]
    if not groups[-1]:raise ValueError("Other group empty")
    out=np.repeat(a[None,:,:],N,axis=0)
    for mask in range(N):
        for j,ids in enumerate(groups):
            if mask & (1<<j):out[mask,ids]=b[ids]
        # Never clip; an infeasible hybrid must be reported.
        ids=[i for i in range(len(names)) if i!=ar]
        out[mask,ar]=1.-out[mask,ids].sum(axis=0)
    if np.min(out)<0 or not np.allclose(out.sum(axis=1),1.,rtol=0,atol=1e-12):
        raise ValueError("Infeasible AR-balanced hybrid")
    if not np.allclose(out[0],a,rtol=0,atol=1e-12) or not np.allclose(out[-1],b,rtol=0,atol=1e-12):
        raise ValueError("Hybrid endpoint mismatch")
    return out

def mobius(v):
    """Anchored factorial contrasts; index 0 is the baseline value."""
    d=np.array(v,float,copy=True)
    if d.shape[0]!=N or not np.isfinite(d).all():raise ValueError("Bad factorial array")
    for j in range(len(GROUPS)):
        for mask in range(N):
            if mask & (1<<j):d[mask]-=d[mask^(1<<j)]
    return d

def shapley(v):
    """Average of all orders, directly from coalition marginal differences."""
    v=np.asarray(v,float)
    if v.shape[0]!=N or not np.isfinite(v).all():raise ValueError("Bad factorial array")
    n=len(GROUPS);s=np.zeros((n,)+v.shape[1:])
    for j in range(n):
        for mask in range(N):
            if not mask&(1<<j):
                k=mask.bit_count()
                s[j]+=factorial(k)*factorial(n-k-1)/factorial(n)*(v[mask|(1<<j)]-v[mask])
    return s

def via_mobius(d):
    return np.stack([sum(d[m]/m.bit_count() for m in range(1,N) if m&(1<<j)) for j in range(len(GROUPS))])

def evaluate(gases,common,hybrids,T,pressure):
    """Return [model,mask,rate,target,z], and elemental/chemical closure scores."""
    T=np.asarray(T,float)
    if hybrids.shape!=(N,len(common),len(T)) or not np.isfinite(T).all() or np.min(T)<=0 or not np.isfinite(pressure) or pressure<=0:
        raise ValueError("Invalid evaluation state")
    rates=np.empty((2,N,3,len(TARGETS),len(T)))
    element=np.empty((2,N,len(T)));gross_closure=np.empty_like(element)
    for k,gas in enumerate(gases):
        if any(gas.multiplier(i)!=1. for i in range(gas.n_reactions)):
            raise ValueError("Non-unity reaction multiplier")
        ix=[gas.species_index(n) for n in common];targets=[gas.species_index(n) for n in TARGETS]
        atoms=np.array([[gas.n_atoms(i,j) for i in range(gas.n_species)] for j in range(gas.n_elements)])
        X=np.zeros(gas.n_species)
        for mask in range(N):
            for j,t in enumerate(T):
                X[ix]=hybrids[mask,:,j]
                gas.TPX=float(t),float(pressure),X
                p,d,w=gas.creation_rates,gas.destruction_rates,gas.net_production_rates
                rates[k,mask,:,:,j]=np.stack([p[targets],d[targets],w[targets]])
                gross=np.maximum(p,d)
                element[k,mask,j]=np.max(abs(atoms@w)/np.maximum(atoms@gross,1e-30))
                gross_closure[k,mask,j]=np.max(abs(p-d-w))/max(float(gross.max()),1e-30)
    if not np.isfinite(rates).all() or not np.isfinite(element).all() or not np.isfinite(gross_closure).all():raise ValueError("Nonfinite kinetics")
    return rates,element,gross_closure

def check_rates(rates,raw,element,gross_closure):
    z=raw["z"];rates=np.asarray(rates,float)
    if rates.shape!=(2,N,3,len(TARGETS),len(z)) or element.shape!=(2,N,len(z)) or gross_closure.shape!=element.shape or not all(np.isfinite(v).all() for v in (rates,element,gross_closure)):
        raise ValueError("Malformed raw rate arrays")
    if min(rates[:,:,0:2].min(),element.min(),gross_closure.min())<0:raise ValueError("Negative gross rates or closure")
    scale=np.maximum(np.max(rates[:,:,:2],axis=(1,2,4)),1e-30)
    intrinsic=float(np.max(abs(rates[:,:,0]-rates[:,:,1]-rates[:,:,2])/scale[:,None,:,None]))
    if max(intrinsic,float(element.max()),float(gross_closure.max()))>CLOSURE:
        raise ValueError("Kinetic conservation gate")
    # D12 donor_on_donor, donor_on_reduced, reduced_on_donor, reduced_on_reduced.
    endpoints=rates[:,[0,N-1]][:,:,:,TARGETS.index("CH3"),:].reshape(4,3,len(z))
    ref=raw["intrinsic"][2:]
    endpoint=float(np.max(abs(endpoints-ref))/max(float(np.max(ref[:,:2])),1e-30))
    if endpoint>ENDPOINT:raise ValueError("D12 CH3 endpoint replay gate")
    return dict(endpoint_replay=endpoint,intrinsic_closure=intrinsic,element_closure=float(element.max()),gross_closure=float(gross_closure.max()))

def factorize(v):
    """Integrated [model,mask,rate,target] -> model-specific and symmetric attribution."""
    d=np.stack([mobius(x) for x in v]);s=np.stack([shapley(x) for x in v])
    sv=np.stack([via_mobius(x) for x in d])
    scale=np.maximum(np.max(abs(v[:,:,:2]),axis=(1,2)),1e-30)
    err=max(float(np.max(abs(s-sv)/scale[:,None,None,:])),
            float(np.max(abs(s.sum(axis=1)-(v[:,-1]-v[:,0]))/scale[:,None,:])),
            float(np.max(abs(d[:,1:].sum(axis=1)-(v[:,-1]-v[:,0]))/scale[:,None,:])))
    if err>CLOSURE:raise ValueError("Shapley/factorial closure gate")
    return d,s,err

def integrated(z,rates,lo,hi):
    return window_integral(z,rates,lo,hi)
