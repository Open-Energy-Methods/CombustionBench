"""Reaction-resolved inventories along the verified idealised quench model.

Net reaction contributions are signed, not sensitivity coefficients.
The sum over reactions must reproduce the closed-parcel inventory change.
"""
import math
import cantera as ct
import numpy as np
from .quench import copy_state, frozen_mix, pollutant_metrics, element_vector

TARGETS=("CO","NO","NO2","OH","NOx")
CHECKPOINTS_MS=(1.,5.,20.)
FLOOR=1e-10
CLOSURE_RTOL=3e-3
CLOSURE_ATOL=2e-10

def stoich_matrix(gas):
    nu=np.asarray(gas.product_stoich_coeffs)-np.asarray(gas.reactant_stoich_coeffs)
    co,no,no2,oh=(nu[gas.species_index(s)] for s in TARGETS[:-1])
    return np.stack((co,no,no2,oh,no+no2))

def inventory(gas, mass_per_primary):
    y=np.asarray(gas.Y);mw=np.asarray(gas.molecular_weights)
    vals=[1000.*mass_per_primary*y[gas.species_index(s)]/mw[gas.species_index(s)] for s in TARGETS[:-1]]
    return np.array(vals+[vals[1]+vals[2]])

def rate_components(gas,mass_per_primary,nu):
    """mol/(kg primary s). ROP in kmol/m3/s, parcel volume/mass=1/rho."""
    scale=1000.*mass_per_primary/gas.density
    forward=np.asarray(gas.forward_rates_of_progress)
    reverse=np.asarray(gas.reverse_rates_of_progress)
    net=nu*np.asarray(gas.net_rates_of_progress)[None,:]*scale
    # Gross production/destruction including both directions, for each species.
    prod=(np.maximum(nu,0)*forward[None,:]+np.maximum(-nu,0)*reverse[None,:])*scale
    loss=(np.maximum(-nu,0)*forward[None,:]+np.maximum(nu,0)*reverse[None,:])*scale
    w=np.asarray(gas.net_production_rates)*scale
    direct=np.array([w[gas.species_index(s)] for s in TARGETS[:-1]])
    direct=np.r_[direct,direct[1]+direct[2]]
    if not np.allclose(net.sum(axis=1),direct,rtol=1e-7,atol=1e-8):
        raise RuntimeError("Instantaneous stoichiometric rate closure failed")
    return net,prod,loss

def sample_grid(n):
    if not isinstance(n,int) or n<100:raise ValueError("n must be integer >=100")
    # Dense logarithmic sampling immediately after frozen mixing, plus linear
    # samples and exact 1/5/20 ms checkpoints. Resolve initial radical transient.
    return np.unique(np.r_[0.,np.geomspace(1e-11,1e-3,n),np.linspace(0.,.001,n+1),np.linspace(.001,.005,n+1),np.linspace(.005,.02,n+1)])

def checkpoint_metrics(gas,mass_per_primary,rates):
    p=pollutant_metrics(gas,mass_per_primary)
    eq=copy_state(gas);eq.equilibrate("TP")
    i=inventory(gas,mass_per_primary)
    net,prod,loss=rates
    total=net.sum(axis=1); gross_loss=loss.sum(axis=1)
    return dict(T_K=float(gas.T),OH_mole_fraction=float(gas["OH"].X[0]),CO_equilibrium_mol_per_kg_primary=float(inventory(eq,mass_per_primary)[0]),CO_mol_per_kg_primary=float(i[0]),NO_mol_per_kg_primary=float(i[1]),NO2_mol_per_kg_primary=float(i[2]),OH_mol_per_kg_primary=float(i[3]),NOx_mol_per_kg_primary=float(i[4]),CO_ppmvd=p["CO_ppmvd"],CO_net_rate_mol_kg_s=float(total[0]),CO_gross_loss_mol_kg_s=float(gross_loss[0]),CO_gross_turnover_ms=float(1000*i[0]/gross_loss[0]) if gross_loss[0]>1e-20 else float("nan"))

def trace(primary,air_ratio,specific_UA,n=800,T_sink_K=700.):
    if not math.isfinite(specific_UA) or specific_UA<0 or not math.isfinite(T_sink_K) or T_sink_K<=0:raise ValueError("Invalid cooling inputs")
    grid=sample_grid(n)
    mixed,_=frozen_mix(primary,air_ratio)
    mass_per_primary=1.+air_ratio
    g=copy_state(mixed);r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False);r.volume=1e-4
    m0=float(r.mass);e0=element_vector(r.phase);p0=float(r.phase.P);h0=float(r.phase.enthalpy_mass)
    sink=copy_state(mixed);sink.TP=T_sink_K,p0;bath=ct.Reservoir(sink,clone=False)
    wall=ct.Wall(r,bath,A=1.,U=specific_UA*m0)
    net=ct.ReactorNet([r]);net.rtol=1e-9;net.atol=1e-15
    nu=stoich_matrix(r.phase)
    i0=inventory(r.phase,mass_per_primary)
    prev=rate_components(r.phase,mass_per_primary,nu)
    cumul=[np.zeros_like(nu) for _ in range(3)]
    flux=float(wall.heat_rate)/m0;Q=0.;last=0.
    snapshots=[dict(time_ms=0.,**checkpoint_metrics(r.phase,mass_per_primary,prev))]
    path=[];checks=[];time_trace=[]
    eqns=r.phase.reaction_equations()
    for t in grid[1:]:
        net.advance(float(t));p=r.phase;dt=float(t-last)
        new=rate_components(p,mass_per_primary,nu)
        for k in range(3):cumul[k]+=.5*(prev[k]+new[k])*dt
        new_flux=float(wall.heat_rate)/m0;Q+=.5*(flux+new_flux)*dt
        last=float(t);prev=new;flux=new_flux
        inv=inventory(p,mass_per_primary)
        # Compact time trace; no fixed-TP equilibrium calls except checkpoints.
        time_trace.append(dict(time_ms=1000*t,T_K=float(p.T),OH_mole_fraction=float(p["OH"].X[0]),CO_mol_per_kg_primary=inv[0],NO_mol_per_kg_primary=inv[1],NO2_mol_per_kg_primary=inv[2],NOx_mol_per_kg_primary=inv[4],CO_net_rate_mol_kg_s=new[0][0].sum(),CO_gross_loss_mol_kg_s=new[2][0].sum()))
        if not any(abs(1000*t-c)<1e-10 for c in CHECKPOINTS_MS):continue
        snapshots.append(dict(time_ms=1000*t,**checkpoint_metrics(p,mass_per_primary,new)))
        dm=abs(float(r.mass)-m0)/m0;de=float(np.max(np.abs(element_vector(p)-e0)));dp=abs(p.P-p0)/p0
        dh=float(p.enthalpy_mass)-h0;energy=abs(dh+Q)/max(abs(dh),abs(Q),1e5)
        if max(dm,de,dp)>1e-6 or energy>5e-4:raise RuntimeError("Parcel conservation gate failed")
        for s,sp in enumerate(TARGETS):
            delta=inv[s]-i0[s];integrated=float(cumul[0][s].sum());err=abs(delta-integrated)
            scale=max(abs(i0[s]),abs(inv[s]),abs(delta),FLOOR)
            checks.append(dict(time_ms=1000*t,species=sp,initial_inventory=i0[s],exit_inventory=inv[s],actual_delta=delta,integrated_net=integrated,abs_residual=err,scaled_residual=err/scale,closure_pass=bool(err<=CLOSURE_ATOL+CLOSURE_RTOL*scale),mass_residual=dm,element_residual=de,pressure_residual=dp,energy_residual_scaled=energy))
            for j,eq in enumerate(eqns):
                if nu[s,j]==0:continue
                path.append(dict(time_ms=1000*t,species=sp,reaction_index=j,equation=eq,stoich_net=nu[s,j],net_mol_per_kg_primary=cumul[0][s,j],gross_production_mol_per_kg_primary=cumul[1][s,j],gross_destruction_mol_per_kg_primary=cumul[2][s,j]))
    return dict(snapshots=snapshots,paths=path,closure=checks,time_trace=time_trace)

def require_closure(result):
    failed=[x for x in result["closure"] if not x["closure_pass"]]
    if failed:raise RuntimeError(f"Integrated reaction budget failed: {failed[:3]}")
