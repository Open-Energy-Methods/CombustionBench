"""D15 reaction-family decomposition of D14 nested CH3 rate attributions."""
import json
import numpy as np
from combustion_bench.common_state_ch3 import family_roster, SCOPES
from combustion_bench.nested_radical_pools import (
    CHILDREN,RADICALS,RATES,N,NR,NC,PARENT_MASKS,ENDPOINT,GRID,CLOSURE,
    vertices,projected_endpoints,conditional_shapley,independent_mobius,outer_weights,
    parent_shapley,integrated,attributions,
)
PROTOCOL="D15_family_nested_attribution_v1"
FOCUS_CHILDREN=("CH4","minor")
METRICS=("nested_other","H+other","OH+other")
BUCKETS=("CH4+H","CH4+OH","CH4+O","other_CH4_CH3","other_CH3")

def bucket(signature):
    sides=tuple(dict(side) for side in json.loads(signature))
    # Orientation-neutral exact elementary stoichiometric families, not kinetic equivalence.
    for radical,product in (("H","H2"),("OH","H2O"),("O","OH")):
        a={"CH4":1.,radical:1.};b={"CH3":1.,product:1.}
        if sides==(a,b) or sides==(b,a):return "CH4+"+radical
    d4=sides[1].get("CH4",0.)-sides[0].get("CH4",0.)
    d3=sides[1].get("CH3",0.)-sides[0].get("CH3",0.)
    return "other_CH4_CH3" if d4*d3<0 else "other_CH3"

def directional(f,r,react,prod,mapping,n):
    """Signed family creation/destruction; retains published negative duplicate rates."""
    p=np.bincount(mapping,weights=prod*f+react*r,minlength=n)
    d=np.bincount(mapping,weights=react*f+prod*r,minlength=n)
    return p,d

def integration_weights(z,windows):
    # Integral of each nodal basis function gives exact linear quadrature weights.
    return np.stack([integrated(z,np.eye(len(z)),lo,hi) for lo,hi in windows])

def evaluate(gases,common,hybrids,T,pressure,z,windows,keys,rosters):
    """Stream spatial integration by vertex. Retain all family integrals and
    all pointwise total rates, plus complete pointwise family endpoint arrays."""
    if hybrids.shape!=(N,len(common),len(z)) or len(T)!=len(z) or not np.isfinite(pressure) or pressure<=0:
        raise ValueError("Invalid hybrid state")
    kf=len(keys);weights=integration_weights(z,windows)
    values=np.empty((2,2,N,3,kf)) # scope, model, vertex, rate, family
    total=np.empty((2,N,3,len(z)))
    endpoints=np.empty((2,2,2,kf,len(z))) # model, endpoint, gross direction, family, node
    for model,(gas,roster) in enumerate(zip(gases,rosters,strict=True)):
        ids,react,prod,rows=roster
        mapping=np.array([keys.index(row["signature"]) for row in rows]);ix=[gas.species_index(n) for n in common]
        X=np.zeros(gas.n_species)
        p=np.empty((kf,len(z)));d=np.empty_like(p)
        for mask in range(N):
            for j,t in enumerate(T):
                X[ix]=hybrids[mask,:,j];gas.TPX=float(t),float(pressure),X
                f=gas.forward_rates_of_progress[ids];r=gas.reverse_rates_of_progress[ids]
                p[:,j],d[:,j]=directional(f,r,react,prod,mapping,kf)
            net=p-d
            total[model,mask]=np.stack([p.sum(axis=0),d.sum(axis=0),net.sum(axis=0)])
            values[:,model,mask,0]=weights@p.T
            values[:,model,mask,1]=weights@d.T
            values[:,model,mask,2]=weights@net.T
            if mask in (0,N-1):endpoints[model,int(mask!=0)]=np.stack([p,d])
    if not all(np.isfinite(v).all() for v in (values,total,endpoints)):raise ValueError("Nonfinite family rates")
    return values,total,endpoints

def norm(a,b,scale):
    a,b=np.asarray(a),np.asarray(b)
    if a.shape!=b.shape or a.shape[0]!=2 or not all(np.isfinite(x).all() for x in (a,b,scale)):
        raise ValueError("Invalid comparison arrays")
    return float(np.max(abs(a-b)/scale.reshape((2,)+(1,)*(a.ndim-1))))

def family_attributions(values,scale):
    """[model,mask,rate,family] -> conditional, nested, pair, closure."""
    x=np.asarray(values,float)
    if x.ndim!=4 or x.shape[:3]!=(2,N,len(RATES)) or not np.isfinite(x).all():raise ValueError("Invalid family integrals")
    y=x.reshape(2,NR,NC,len(RATES),x.shape[-1])
    cond=np.stack([conditional_shapley(v) for v in y])
    alt=np.stack([independent_mobius(v) for v in y])
    nested=np.einsum("r,mrjkf->mjkf",outer_weights(),cond)
    pair=np.stack([cond[:,1<<j]-cond[:,0] for j in range(len(RADICALS))],axis=1)
    target_pair=np.stack([(y[:,1<<j,-1]-y[:,1<<j,0])-(y[:,0,-1]-y[:,0,0]) for j in range(len(RADICALS))],axis=1)
    parent=np.stack([parent_shapley(v) for v in x[:,list(PARENT_MASKS)]])
    closure=max(norm(cond,alt,scale),norm(cond.sum(axis=2),y[:,:,-1]-y[:,:,0],scale),
                norm(nested.sum(axis=1),parent[:,-1],scale),norm(pair.sum(axis=2),target_pair,scale))
    if closure>CLOSURE:raise ValueError("Family allocation closure gate")
    return cond,nested,pair,closure

def check(raw,parent,d12,windows,rosters,keys):
    """Independent pointwise total and D12 family-boundary replay; integrated
    all-family closure and exact D14 vertex replay for both spatial scopes."""
    z=parent["z"];total,ep,v=raw["total"],raw["family_endpoints"],raw["integrals"]
    f=len(keys);nz=len(z)
    if total.shape!=(2,N,3,nz) or ep.shape!=(2,2,2,f,nz) or v.shape!=(2,2,N,3,f) or not all(np.isfinite(x).all() for x in (total,ep,v)):
        raise ValueError("Malformed family arrays")
    ref=parent["rates"];scale=np.maximum(np.max(abs(ref[:,:,:2]),axis=(1,2,3)),1e-30)
    point=norm(total,ref,scale)
    gross=norm(total[:,:,0]-total[:,:,1],total[:,:,2],scale)
    # D12 projected evaluations [A(A), A(B), B(A), B(B)].
    endpoint_ref=np.stack([d12["production"][2:],d12["destruction"][2:]],axis=1).reshape(2,2,2,f,nz)
    boundary=norm(ep,endpoint_ref,scale)
    if point>ENDPOINT or boundary>ENDPOINT or gross>CLOSURE:raise ValueError("Pointwise D14/D12 replay gate")
    results=[];integral_error=0.;source_closure=0.;attrib_error=0.
    for s,(lo,hi) in enumerate(windows):
        i=integrated(z,ref,lo,hi);sc=np.maximum(np.max(abs(i[:,:,:2]),axis=(1,2)),1e-30)
        x=v[s];q=x.sum(axis=-1)
        # Exact absent family zero, not silently imputed data.
        for model,roster in enumerate(rosters):
            absent=[j for j,k in enumerate(keys) if k not in {r["signature"] for r in roster}]
            if np.any(x[model,:,:,absent]) or np.any(ep[model,:,:,absent]):raise ValueError("Absent family has nonzero source")
        integral_error=max(integral_error,norm(q,i,sc),norm(q,integrated(z,total,lo,hi),sc))
        source_closure=max(source_closure,norm(x[:,:,0]-x[:,:,1],x[:,:,2],sc))
        # Also compare each integrated endpoint family to its own retained pointwise data.
        ep_i=integrated(z,ep,lo,hi)
        source_closure=max(source_closure,norm(x[:,[0,N-1],:2],ep_i,sc))
        fc,fa,fp,cl=family_attributions(x,sc)
        pc,pa,pp,_,_=attributions(i)
        attrib_error=max(attrib_error,norm(fc.sum(axis=-1),pc,sc),norm(fa.sum(axis=-1),pa,sc),norm(fp.sum(axis=-1),pp,sc))
        results.append((x,fc,fa,fp,cl,sc))
    if integral_error>ENDPOINT or source_closure>CLOSURE or attrib_error>ENDPOINT:raise ValueError("Integrated D14 reconstruction gate")
    return results,dict(pointwise_replay=point,d12_family_replay=boundary,total_direction_closure=gross,integral_replay=integral_error,family_direction_closure=source_closure,attribution_replay=attrib_error)
