"""D14 hierarchical attribution of D13's other pool, exact conditional Shapley."""
from math import factorial
import numpy as np
from combustion_bench.radical_pool_factorial import (
    GROUPS as PARENT_GROUPS,TARGETS,RATES,BALANCE,ENDPOINT,GRID,CLOSURE,
    vertices as parent_vertices,projected_endpoints,integrated,shapley as parent_shapley,
)
PROTOCOL="D14_nested_other_pool_v1"
CHILDREN=("CH4","H2","O2","H2O","COx","minor")
RADICALS=TARGETS
NR=1<<len(RADICALS)
NC=1<<len(CHILDREN)
N=NR*NC
# Parent masks use low four radical bits and high other bit.
PARENT_MASKS=tuple(r*NC+c for c in (0,NC-1) for r in range(NR))

def groups(names):
    names=list(names)
    required=set(RADICALS+("AR","CH4","H2","O2","H2O","CO","CO2"))
    if len(set(names))!=len(names) or not required<=set(names):raise ValueError("Invalid common roster")
    g=[(n,) for n in RADICALS+CHILDREN[:4]]+[("CO","CO2")]
    g.append(tuple(n for n in names if n!="AR" and n not in set(sum(g,()))))
    if not g[-1]:raise ValueError("Empty minor species group")
    return g

def vertices(a,b,names):
    """Vertex index r*64+c (radical/child mask); AR is exact complement."""
    names=list(names);a,b=np.asarray(a,float),np.asarray(b,float)
    parent=parent_vertices(a,b,names) # original shape, feasibility, endpoint checks
    ids=[[names.index(n) for n in g] for g in groups(names)]
    ar=names.index(BALANCE);others=[j for j in range(len(names)) if j!=ar]
    v=np.repeat(a[None,:,:],N,axis=0)
    for i,ix in enumerate(ids):
        mask=(np.arange(N)&(1<<(i+len(CHILDREN) if i<len(RADICALS) else i-len(RADICALS))))!=0
        v[np.ix_(mask,ix,np.arange(a.shape[1]))]=b[ix][None,:,:]
    v[:,ar,:]=1.-v[:,others,:].sum(axis=1)
    if np.min(v)<0 or not np.isfinite(v).all() or np.max(abs(v.sum(axis=1)-1.))>1e-12:raise ValueError("Infeasible hybrid")
    if not np.allclose(v[list(PARENT_MASKS)],parent,rtol=0.,atol=1e-12):raise ValueError("D13 parent composition replay")
    return v

def conditional_shapley(v):
    """v[radical mask, child mask, ...]; exact Shapley within each outer context."""
    x=np.asarray(v,float)
    if x.shape[:2]!=(NR,NC) or not np.isfinite(x).all():raise ValueError("Invalid nested vertices")
    result=np.zeros((NR,len(CHILDREN))+x.shape[2:])
    n=len(CHILDREN)
    for j in range(n):
        for c in range(NC):
            if not c&(1<<j):
                k=c.bit_count()
                result[:,j]+=factorial(k)*factorial(n-k-1)/factorial(n)*(x[:,c|(1<<j)]-x[:,c])
    return result

def independent_mobius(v):
    """Equivalent conditional Shapley computed by exact inner Möbius shares."""
    x=np.array(v,float,copy=True)
    for j in range(len(CHILDREN)):
        for c in range(NC):
            if c&(1<<j):x[:,c]-=x[:,c^(1<<j)]
    return np.stack([sum(x[:,c]/c.bit_count() for c in range(1,NC) if c&(1<<j)) for j in range(len(CHILDREN))],axis=1)

def outer_weights():
    # Weight is Shapley probability of a particular radical coalition before other.
    n=len(RADICALS)+1
    return np.array([factorial(r.bit_count())*factorial(n-r.bit_count()-1)/factorial(n) for r in range(NR)])

def attributions(values):
    """[chemistry,mask,rate] -> conditional, nested and anchored pair shares."""
    x=np.asarray(values,float)
    if x.shape!=(2,N,len(RATES)) or not np.isfinite(x).all():raise ValueError("Invalid integrated vertices")
    y=x.reshape(2,NR,NC,len(RATES))
    cond=np.stack([conditional_shapley(z) for z in y])
    alt=np.stack([independent_mobius(z) for z in y])
    allocation=np.einsum("r,mrjk->mjk",outer_weights(),cond)
    parent=x[:,list(PARENT_MASKS),:]
    parent_phi=np.stack([parent_shapley(z) for z in parent])
    # Exact anchored D13 radical+other contrast from difference of child shares.
    pair=np.stack([cond[:,1<<j]-cond[:,0] for j in range(len(RADICALS))],axis=1)
    target_pair=np.stack([(y[:,1<<j,-1]-y[:,1<<j,0])-(y[:,0,-1]-y[:,0,0]) for j in range(len(RADICALS))],axis=1)
    scale=np.maximum(np.max(abs(x[:,:,:2]),axis=(1,2)),1e-30)
    def err(a,b):return float(np.max(abs(a-b)/scale.reshape((2,)+(1,)*(a.ndim-1))))
    closure=max(err(cond,alt),err(cond.sum(axis=2),y[:,:,-1]-y[:,:,0]),
                err(allocation.sum(axis=1),parent_phi[:,-1]),err(pair.sum(axis=2),target_pair))
    if closure>CLOSURE:raise ValueError("Nested attribution closure gate")
    return cond,allocation,pair,parent_phi,closure

def evaluate(gases,common,hybrids,T,pressure):
    """Only CH3 rates retained; all-species conservation evaluated at every state."""
    T=np.asarray(T,float)
    if hybrids.shape!=(N,len(common),len(T)) or not np.isfinite(T).all() or np.min(T)<=0 or not np.isfinite(pressure) or pressure<=0:raise ValueError("Invalid evaluation state")
    rates=np.empty((2,N,3,len(T)));element=np.zeros((2,N));gross_closure=np.zeros_like(element)
    for k,gas in enumerate(gases):
        if any(gas.multiplier(i)!=1. for i in range(gas.n_reactions)):raise ValueError("Non-unity reaction multiplier")
        ix=[gas.species_index(n) for n in common];target=gas.species_index("CH3")
        atoms=np.array([[gas.n_atoms(i,j) for i in range(gas.n_species)] for j in range(gas.n_elements)])
        X=np.zeros(gas.n_species)
        for mask in range(N):
            for j,t in enumerate(T):
                X[ix]=hybrids[mask,:,j];gas.TPX=float(t),float(pressure),X
                p,d,w=gas.creation_rates,gas.destruction_rates,gas.net_production_rates
                rates[k,mask,:,j]=p[target],d[target],w[target]
                gross=np.maximum(p,d)
                element[k,mask]=max(element[k,mask],float(np.max(abs(atoms@w)/np.maximum(atoms@gross,1e-30))))
                gross_closure[k,mask]=max(gross_closure[k,mask],float(np.max(abs(p-d-w))/max(float(gross.max()),1e-30)))
    return rates,element,gross_closure

def check_rates(rates,old,element,gross_closure,z):
    if rates.shape!=(2,N,3,len(z)) or element.shape!=(2,N) or gross_closure.shape!=element.shape or not all(np.isfinite(v).all() for v in (rates,element,gross_closure)):raise ValueError("Malformed rates")
    if min(rates[:,:,:2].min(),element.min(),gross_closure.min())<0:raise ValueError("Negative gross rates or closure")
    scale=np.maximum(np.max(rates[:,:,:2],axis=(1,2,3)),1e-30)
    intrinsic=float(np.max(abs(rates[:,:,0]-rates[:,:,1]-rates[:,:,2])/scale[:,None,None]))
    ref=old["rates"][:,:,:,TARGETS.index("CH3"),:]
    replay=float(np.max(abs(rates[:,list(PARENT_MASKS)]-ref)/np.maximum(np.max(ref[:,:,:2],axis=(1,2,3)),1e-30)[:,None,None,None]))
    if max(intrinsic,float(element.max()),float(gross_closure.max()))>CLOSURE:raise ValueError("Kinetic conservation gate")
    if replay>ENDPOINT:raise ValueError("All 32 D13 CH3 boundary vertices replay gate")
    return dict(parent_replay=replay,intrinsic_closure=intrinsic,element_closure=float(element.max()),gross_closure=float(gross_closure.max()))
