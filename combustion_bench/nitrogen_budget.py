"""Stage-resolved nitrogen-atom budgets and elementary-reaction attribution.

Units: mol N atoms per kg original primary products, including two N atoms
per N2/N2O molecule. NOx is the molar NO+NO2 sum, not a regulatory mass basis.
Neither reaction grouping nor net attribution is a kinetic sensitivity.
"""
import math
import cantera as ct
import numpy as np
from .quench import copy_state,frozen_mix,air_state,element_vector

POOLS=("N2","NO","NO2","N2O","other_N","NOx","total_N")
FAMILIES=("extended_Zeldovich","NO_HO2_exchange","NO_O_association","NO2_O_exchange","NO2_H_exchange","other_NO_NO2_exchange","other_NOx_transfer","other_N_chemistry")
ATOL=2e-8
RTOL=3e-3

def pool_matrix(g):
    n=np.array([g.n_atoms(k,"N") for k in range(g.n_species)],dtype=float)
    a=np.zeros((len(POOLS),g.n_species))
    for k,s in enumerate(g.species_names):
        if n[k]==0:continue
        row=POOLS.index(s) if s in ("N2","NO","NO2","N2O") else POOLS.index("other_N")
        a[row,k]=n[k]
    a[5]=a[1]+a[2];a[6]=a[:5].sum(axis=0)
    if not np.array_equal(a[6],n):raise RuntimeError("N atom pool partition failed")
    return a

def inventory(g,mass_factor,a=None):
    if a is None:a=pool_matrix(g)
    return a@(1000.*mass_factor*np.asarray(g.Y)/np.asarray(g.molecular_weights))

def net_signature(reactants,products):
    """Cancel spectators; canonical reversible stoichiometric identity."""
    keys=set(reactants)|set(products)
    d={k:products.get(k,0.)-reactants.get(k,0.) for k in keys}
    return frozenset((frozenset((k,-v) for k,v in d.items() if v<0),frozenset((k,v) for k,v in d.items() if v>0)))

def sig(r,p):return net_signature(r,p)
NAMED={
    "extended_Zeldovich":(
        sig({"N2":1,"O":1},{"NO":1,"N":1}),
        sig({"N":1,"O2":1},{"NO":1,"O":1}),
        sig({"N":1,"OH":1},{"NO":1,"H":1}),
    ),
    "NO_HO2_exchange":(sig({"NO":1,"HO2":1},{"NO2":1,"OH":1}),),
    "NO_O_association":(sig({"NO":1,"O":1},{"NO2":1}),),
    "NO2_O_exchange":(sig({"NO2":1,"O":1},{"NO":1,"O2":1}),),
    "NO2_H_exchange":(sig({"NO2":1,"H":1},{"NO":1,"OH":1}),),
}

def reaction_structure(g):
    a=pool_matrix(g)
    nu=a@(np.asarray(g.product_stoich_coeffs)-np.asarray(g.reactant_stoich_coeffs))
    if not np.allclose(nu[6],0.,atol=1e-10):raise RuntimeError("Reaction nitrogen-atom imbalance")
    labels=[]
    for j,r in enumerate(g.reactions()):
        ident=net_signature(r.reactants,r.products)
        named=next((k for k,v in NAMED.items() if ident in v),None)
        if named:label=named
        elif nu[5,j]==0 and nu[1,j]!=0 and nu[2,j]==-nu[1,j]:label="other_NO_NO2_exchange"
        elif nu[5,j]!=0:label="other_NOx_transfer"
        else:label="other_N_chemistry"
        labels.append(label)
    # Named exchange reactions transfer between NO and NO2, not net NOx.
    for j,l in enumerate(labels):
        if l in ("NO_HO2_exchange","NO_O_association","NO2_O_exchange","NO2_H_exchange","other_NO_NO2_exchange") and nu[5,j]!=0:
            raise RuntimeError("Exchange classification inconsistent")
    return a,nu,np.array(labels),g.reaction_equations()

def progress(g,mass_factor):
    # mol reaction progress/kg primary/s; 1/rho is volume per unit gas mass.
    return np.asarray(g.net_rates_of_progress)*1000.*mass_factor/g.density

def evaluate(g,initial,integrated,structure,mass_factor,stage,time_ms,extra):
    a,nu,labels,eqns=structure
    final=inventory(g,mass_factor,a)
    contribution=nu*integrated[None,:]
    summed=contribution.sum(axis=1);delta=final-initial
    closure=[];families=[];reactions=[]
    for k,p in enumerate(POOLS):
        # Bulk N2/total inventory must not mask a small chemical change.
        scale=max(abs(delta[k]),1e-10) if p in ("N2","total_N") else max(abs(initial[k]),abs(final[k]),abs(delta[k]),1e-10)
        error=abs(delta[k]-summed[k])
        closure.append(dict(stage=stage,time_ms=time_ms,pool=p,initial=initial[k],final=final[k],actual_delta=delta[k],integrated_net=summed[k],absolute_residual=error,scaled_residual=error/scale,tolerance=ATOL+RTOL*scale,passed=bool(error<=ATOL+RTOL*scale),**extra))
        for f in FAMILIES:
            families.append(dict(stage=stage,time_ms=time_ms,pool=p,family=f,net_mol_N_per_kg_primary=float(contribution[k,labels==f].sum())))
        for j in np.flatnonzero(nu[k]):
            reactions.append(dict(stage=stage,time_ms=time_ms,pool=p,reaction_index=int(j),equation=eqns[j],family=labels[j],net_mol_N_per_kg_primary=contribution[k,j]))
    state=dict(stage=stage,time_ms=time_ms,T_K=float(g.T),OH_X=float(g["OH"].X[0]),HO2_X=float(g["HO2"].X[0]),NO2_fraction_of_NOx=float(final[2]/final[5]) if final[5]>1e-12 else float("nan"))
    state.update({p+"_mol_N_per_kg_primary":float(final[k]) for k,p in enumerate(POOLS)})
    return dict(closure=closure,families=families,reactions=reactions,states=[state])

def ensure_closure(result):
    bad=[x for x in result["closure"] if not x["passed"]]
    if bad:raise RuntimeError(f"N stage inventory closure failed: {bad[:3]}")

def psr_budget(fresh,psr,actual_ms,*,mass_residual,flow_residual):
    """Steady open PSR: source rate times actual inventory time."""
    if not math.isfinite(actual_ms) or actual_ms<=0:raise ValueError("Invalid actual residence time")
    if not all(math.isfinite(x) and 0<=x<=1e-5 for x in (mass_residual,flow_residual)):raise ValueError("Invalid measured PSR closure residual")
    st=reaction_structure(psr);initial=inventory(fresh,1.,st[0])
    integrated=progress(psr,1.)*actual_ms*1e-3
    return evaluate(psr,initial,integrated,st,1.,"PSR",actual_ms,dict(mass_residual=float(mass_residual),flow_residual=float(flow_residual),element_residual=float(np.max(np.abs(element_vector(psr)-element_vector(fresh)))),pressure_residual=abs(psr.P-fresh.P)/fresh.P,energy_residual_scaled=abs(psr.enthalpy_mass-fresh.enthalpy_mass)/max(abs(fresh.enthalpy_mass),1e5)))

def grid_for(times,n):
    t=np.asarray(times,dtype=float)*1e-3
    if n<100 or len(t)==0 or not np.isfinite(t).all() or t[0]<=0 or np.any(np.diff(t)<=0):raise ValueError("Invalid time grid")
    return np.unique(np.r_[0.,np.geomspace(1e-11,min(t[0],.001),n),*[np.linspace(a,b,n+1) for a,b in zip(np.r_[0.,t[:-1]],t)]])

def parcel_budget(initial_state,mass_factor,conductance,times,stage,n=1600):
    """Closed constant-pressure PFR parcel or cooled post-mix parcel."""
    if mass_factor<=0 or conductance<0:raise ValueError("Invalid parcel inputs")
    g=copy_state(initial_state);r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False);r.volume=1e-4
    m0=float(r.mass);p0=float(r.phase.P);h0=float(r.phase.enthalpy_mass);e0=element_vector(r.phase)
    sink=copy_state(g);sink.TP=700.,p0;bath=ct.Reservoir(sink,clone=False)
    wall=ct.Wall(r,bath,A=1.,U=conductance*m0)
    net=ct.ReactorNet([r]);net.rtol=1e-9;net.atol=1e-15
    st=reaction_structure(r.phase);inv0=inventory(r.phase,mass_factor,st[0])
    prev=progress(r.phase,mass_factor);integrated=np.zeros(r.phase.n_reactions)
    last=0.;flux=float(wall.heat_rate)/m0;Q=0.
    out={k:[] for k in ("closure","families","reactions","states")}
    for t in grid_for(times,n)[1:]:
        net.advance(float(t));p=r.phase;dt=float(t-last)
        new=progress(p,mass_factor);integrated+=.5*(prev+new)*dt
        new_flux=float(wall.heat_rate)/m0;Q+=.5*(flux+new_flux)*dt
        prev=new;flux=new_flux;last=float(t)
        if not any(abs(1000*t-c)<1e-9 for c in times):continue
        dm=abs(r.mass-m0)/m0;de=float(np.max(np.abs(element_vector(p)-e0)));dp=abs(p.P-p0)/p0
        dh=float(p.enthalpy_mass)-h0;energy=abs(dh+Q)/max(abs(dh),abs(Q),1e5)
        if max(dm,de,dp)>1e-6 or energy>5e-4:raise RuntimeError("Parcel conservation gate failed")
        z=evaluate(p,inv0,integrated,st,mass_factor,stage,1000*t,dict(mass_residual=dm,element_residual=de,pressure_residual=dp,energy_residual_scaled=energy))
        for k in out:out[k].extend(z[k])
    return out,copy_state(r.phase)

def mix_budget(primary,air_ratio):
    mixed,info=frozen_mix(primary,air_ratio)
    air=air_state(primary,700.)
    a=pool_matrix(primary);initial=inventory(primary,1.,a);added=inventory(air,air_ratio,a);final=inventory(mixed,1.+air_ratio,a)
    rows=[]
    for k,p in enumerate(POOLS):
        error=abs(final[k]-initial[k]-added[k])
        if error>1e-8+1e-8*abs(final[k]):raise RuntimeError("Mix nitrogen pool closure failed")
        rows.append(dict(pool=p,primary=initial[k],added_air=added[k],mixed=final[k],absolute_residual=error))
    return mixed,rows
