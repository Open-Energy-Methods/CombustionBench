"""Finite, symmetric log-rate perturbations on the fixed post-mixing state.

The base mechanism files are never edited. Multipliers are applied in memory
to both reaction directions, then discarded with that fresh parcel.
"""
import math
import cantera as ct
import numpy as np
from .quench import copy_state, frozen_mix, element_vector, pollutant_metrics
from .nitrogen_budget import net_signature, reaction_structure, inventory

GROUPS=("CO_OH","extended_Zeldovich","NO_HO2_exchange","NO_O_association","other_NOx_transfer")
TIMES=(1.,5.,20.)
FIELDS=("T_K","CO_mol_per_kg_primary","NO_mol_per_kg_primary","NO2_mol_per_kg_primary","NOx_mol_per_kg_primary","OH_X","HO2_X","N2O_mol_N_per_kg_primary","other_N_mol_N_per_kg_primary")
FLOOR=1e-12

def groups(gas):
    _,_,labels,_=reaction_structure(gas)
    sig=net_signature({"CO":1,"OH":1},{"CO2":1,"H":1})
    mapping={"CO_OH":[j for j,r in enumerate(gas.reactions()) if net_signature(r.reactants,r.products)==sig]}
    mapping.update({k:np.flatnonzero(labels==k).tolist() for k in GROUPS[1:]})
    if any(not v for v in mapping.values()):raise RuntimeError("Missing selected reaction group")
    flat=[j for v in mapping.values() for j in v]
    if len(flat)!=len(set(flat)):raise RuntimeError("Selected groups overlap")
    return mapping

def apply(gas,indices,factor):
    if not math.isfinite(factor) or factor<=0:raise ValueError("Positive finite multiplier required")
    if len(set(indices))!=len(indices) or any(j<0 or j>=gas.n_reactions for j in indices):raise ValueError("Invalid reaction indices")
    if any(gas.multiplier(j)!=1. for j in range(gas.n_reactions)):raise ValueError("Fresh unmodified kinetics required")
    before_f=gas.forward_rates_of_progress.copy();before_r=gas.reverse_rates_of_progress.copy()
    expected=np.ones(gas.n_reactions)
    for j in indices:
        gas.set_multiplier(factor,j);expected[j]=factor
    actual=np.array([gas.multiplier(j) for j in range(gas.n_reactions)])
    np.testing.assert_array_equal(actual,expected)
    # Check that both directions are scaled at identical T,P,Y.
    np.testing.assert_allclose(gas.forward_rates_of_progress,before_f*expected,rtol=1e-8,atol=1e-25)
    np.testing.assert_allclose(gas.reverse_rates_of_progress,before_r*expected,rtol=1e-8,atol=1e-25)

def metrics(gas,w):
    out=pollutant_metrics(gas,w);n=inventory(gas,w)
    out.update(OH_X=float(gas["OH"].X[0]),HO2_X=float(gas["HO2"].X[0]),N2O_mol_N_per_kg_primary=float(n[3]),other_N_mol_N_per_kg_primary=float(n[4]),total_N_mol_per_kg_primary=float(n[6]))
    return out

def simulate(primary,air,u,group="baseline",factor=1.,n=320):
    if not math.isfinite(u) or u<0 or n<100:raise ValueError("Invalid cooling inputs")
    if group not in ("baseline",*GROUPS):raise ValueError("Unknown group")
    if group=="baseline" and factor!=1.:raise ValueError("Baseline multiplier must be one")
    mixed,_=frozen_mix(primary,air)
    w=1.+air;g=copy_state(mixed)
    r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False);r.volume=1e-4
    idx=[] if group=="baseline" else groups(r.phase)[group]
    apply(r.phase,idx,factor)
    m0=float(r.mass);p0=float(r.phase.P);h0=float(r.phase.enthalpy_mass);e0=element_vector(r.phase)
    initial=metrics(r.phase,w)
    sink=copy_state(mixed);sink.TP=700.,p0;bath=ct.Reservoir(sink,clone=False)
    wall=ct.Wall(r,bath,A=1.,U=u*m0)
    net=ct.ReactorNet([r]);net.rtol=1e-9;net.atol=1e-15
    prev_t=0.;prev_flux=float(wall.heat_rate)/m0;Q=0.;rows=[]
    for end in TIMES:
        for t in np.linspace(prev_t,end*1e-3,n+1)[1:]:
            net.advance(float(t));flux=float(wall.heat_rate)/m0
            Q+=.5*(prev_flux+flux)*(t-prev_t);prev_t=float(t);prev_flux=flux
        p=r.phase;dm=abs(r.mass-m0)/m0;de=float(np.max(np.abs(element_vector(p)-e0)));dp=abs(p.P-p0)/p0
        dh=float(p.enthalpy_mass)-h0;energy=abs(dh+Q)/max(abs(dh),abs(Q),1e5)
        v=metrics(p,w);dn=abs(v["total_N_mol_per_kg_primary"]-initial["total_N_mol_per_kg_primary"])
        if max(dm,de,dp)>1e-6 or energy>5e-4 or dn>1e-7:raise RuntimeError("Perturbed parcel closure failed")
        if not all(math.isfinite(v[k]) and v[k]>=-1e-12 for k in FIELDS):raise RuntimeError("Invalid perturbed state")
        rows.append(dict(time_ms=end,group=group,factor=factor,affected_reactions=len(idx),mass_residual=dm,element_residual=de,pressure_residual=dp,energy_residual_scaled=energy,N_atom_residual=dn,initial_NOx=initial["NOx_mol_per_kg_primary"],initial_CO=initial["CO_mol_per_kg_primary"],net_NOx_change=v["NOx_mol_per_kg_primary"]-initial["NOx_mol_per_kg_primary"],**{k:v[k] for k in FIELDS}))
    # No perturbation may survive outside the local phase.
    if any(primary.multiplier(j)!=1. for j in range(primary.n_reactions)):raise RuntimeError("Primary mechanism mutated")
    return rows

def sensitivity(low,base,high,lo,hi,floor=FLOOR):
    """Finite secant in log multiplier, with explicit denominator guard."""
    if not all(math.isfinite(v) for v in (low,base,high,lo,hi,floor)) or not 0<lo<1<hi or not math.isclose(lo*hi,1.,rel_tol=1e-12) or floor<=0:raise ValueError("Invalid symmetric perturbation")
    width=math.log(hi)-math.log(lo)
    absolute=(high-low)/width
    return dict(absolute_log_rate_secant=absolute,baseline_normalized_secant=absolute/base if base>floor else float("nan"),log_output_secant=(math.log(high)-math.log(low))/width if min(low,base,high)>floor else float("nan"),low_minus_baseline=low-base,high_minus_baseline=high-base)
