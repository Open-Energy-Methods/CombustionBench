"""D12 symmetric reaction-source comparison on pairwise common projected states."""
import numpy as np
from combustion_bench.ch3_kinetic_diagnosis import reaction_metadata,closure_error,window_integral

PROTOCOL="D12_common_state_ch3_decomposition_v1"
EVALS=("donor_native","reduced_native","donor_on_donor","donor_on_reduced","reduced_on_donor","reduced_on_reduced")
SCOPES=("original_domain","measured_CH3_window")
LEVELS=("fine","extra")
REPLAY=.001
NATIVE_BUDGET_REPLAY=.005
GRID_GATE=.05
CLOSURE=1e-9
PROJECTION_ATTENTION=.02

def native(s):
    return dict(z=np.asarray(s["grid_m"]),T=np.asarray(s["T_K"]),X=np.asarray(s["X"]),species=np.array(s["species_names"]))

def normalized(X):
    X=np.asarray(X,float)
    if X.ndim!=2 or not np.isfinite(X).all():raise ValueError("Invalid native mole fractions")
    Y=np.maximum(X,0.);total=Y.sum(axis=0)
    if np.min(total)<=0:raise ValueError("Empty mixture")
    Y/=total
    correction=float(np.max(abs(Y-X)))
    if correction>1e-6:raise ValueError("Normalization change exceeds 1e-6")
    return Y,correction

def validate_state(raw,case):
    z,T,X,names=raw["z"],raw["T"],raw["X"],raw["species"].tolist()
    if z.ndim!=1 or len(z)<3 or not np.isfinite(z).all() or np.any(np.diff(z)<=0) or abs(z[0]-case["z_m"][0])>1e-12 or abs(z[-1]-case["z_m"][-1])>1e-10:raise ValueError("Invalid native grid")
    if T.shape!=z.shape or not np.isfinite(T).all() or np.max(abs(T-np.interp(z,case["z_m"],case["T_K"])))>1.:raise ValueError("Native temperature mismatch")
    if X.shape!=(len(names),len(z)) or len(names)!=len(set(names)) or "CH3" not in names:raise ValueError("Invalid species roster")
    normalized(X)

def project(X,names,common):
    pos=[names.index(n) for n in common];values=X[pos]
    retained=values.sum(axis=0)
    if np.min(retained)<=0 or np.max(retained)>1.+1e-12:raise ValueError("Invalid retained common-species fraction")
    return values/retained,np.clip(1.-retained,0.,1.)

def embed(projected,common,names):
    X=np.zeros((len(names),projected.shape[1]))
    for i,n in enumerate(common):X[names.index(n)]=projected[i]
    return X

def aligned(a,b,case):
    for x in (a,b):validate_state(x,case)
    # Both original grids have the same endpoints by construction. Refuse even
    # subtle spatial extrapolation rather than silently clip a nonidentical domain.
    if a["z"][0]!=b["z"][0] or a["z"][-1]!=b["z"][-1]:raise ValueError("Native grid domain mismatch")
    z=np.unique(np.r_[a["z"],b["z"]]);T=np.interp(z,case["z_m"],case["T_K"])
    names=[a["species"].tolist(),b["species"].tolist()]
    common=sorted(set(names[0])&set(names[1]))
    if not {"CH3","CH4","H2","O2","H","OH","AR"}<=set(common):raise ValueError("Required exact-name common species absent")
    ns=[];native_T=[];projected=[];omitted=[];correction=[]
    for st,n in zip((a,b),names,strict=True):
        x,c=normalized(np.stack([np.interp(z,st["z"],row) for row in st["X"]]))
        t=np.interp(z,st["z"],st["T"]);p,o=project(x,n,common)
        ns.append(x);native_T.append(t);projected.append(p);omitted.append(o);correction.append(c)
    inputs=[(0,native_T[0],ns[0]),(1,native_T[1],ns[1]),
            (0,T,embed(projected[0],common,names[0])),(0,T,embed(projected[1],common,names[0])),
            (1,T,embed(projected[0],common,names[1])),(1,T,embed(projected[1],common,names[1]))]
    return z,common,np.stack(omitted),np.array(correction),np.stack(native_T),T,inputs

def family_roster(gas):
    ids,react,prod,rows=reaction_metadata(gas)
    if any(gas.multiplier(i)!=1. for i in range(gas.n_reactions)):raise ValueError("Non-unity reaction multiplier")
    return ids,react,prod,rows

def evaluate(gases,rosters,keys,inputs,pressure):
    """Native reaction rates summed by stoichiometric signature, retaining signs."""
    pp=[];dd=[];intrinsic=[]
    for which,T,X in inputs:
        gas=gases[which];ids,react,prod,rows=rosters[which]
        mapped=np.array([keys.index(r["signature"]) for r in rows]);k=gas.species_index("CH3")
        p=np.zeros((len(keys),len(T)));d=np.zeros_like(p);species=np.empty((3,len(T)))
        for j,t in enumerate(T):
            gas.TPX=float(t),pressure,X[:,j]
            f,r=gas.forward_rates_of_progress[ids],gas.reverse_rates_of_progress[ids]
            np.add.at(p[:,j],mapped,prod*f+react*r)
            np.add.at(d[:,j],mapped,react*f+prod*r)
            species[:,j]=[gas.creation_rates[k],gas.destruction_rates[k],gas.net_production_rates[k]]
        if closure_error(p,d,p-d,species)>CLOSURE:raise RuntimeError("CH3 family closure failed")
        pp.append(p);dd.append(d);intrinsic.append(species)
    return np.stack(pp),np.stack(dd),np.stack(intrinsic)

def decomposition(v):
    """v[6,...] is native A,B then A(A), A(B), B(A), B(B)."""
    # Two orderings averaged; projection correction bridges native and common states.
    a,b,aa,ab,ba,bb=np.asarray(v,float)
    chemistry=.5*((ba-aa)+(bb-ab))
    state=.5*((ab-aa)+(bb-ba))
    donor_projection=a-aa;reduced_projection=b-bb
    projection=reduced_projection-donor_projection
    native_gap=b-a
    return dict(native_gap=native_gap,chemistry=chemistry,state=state,projection=projection,donor_projection=donor_projection,reduced_projection=reduced_projection,
                residual=native_gap-chemistry-state-projection)

def integrate(z,p,d,lo,hi):
    P=window_integral(z,p,lo,hi);D=window_integral(z,d,lo,hi)
    return np.stack([P,D,P-D],axis=1) # six evaluations, three directional quantities, families

def diagnostic_rows(z,p,d,intrinsic,keys,lo,hi):
    if p.shape!=(6,len(keys),len(z)) or d.shape!=p.shape or intrinsic.shape!=(6,3,len(z)):raise ValueError("Rate array shape mismatch")
    if not np.isfinite(p).all() or not np.isfinite(d).all():raise ValueError("Nonfinite family rates")
    err=max(closure_error(p[i],d[i],p[i]-d[i],intrinsic[i]) for i in range(6))
    if err>CLOSURE:raise ValueError("Intrinsic source closure gate failed")
    values=integrate(z,p,d,lo,hi)
    scale=max(float(np.max(abs(values[:2,:2].sum(axis=-1)))),1e-30)
    dec=decomposition(values)
    closure=float(np.max(abs(dec["residual"]))/scale)
    if closure>CLOSURE:raise ValueError("Decomposition closure failed")
    return values,dec,scale,err,closure
