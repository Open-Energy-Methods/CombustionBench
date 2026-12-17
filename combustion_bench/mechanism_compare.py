"""Matched end-to-end mechanism comparisons; never map species between mechanisms."""
import math
import cantera as ct
import numpy as np
from .mixtures import make_unburnt
from .quench import copy_state, element_vector, pollutant_metrics, study_case
from .reactor_network import _pfr_trace, EXTINCTION_MARGIN_K
from .residence_audit import mass_flow_for_time

REQUIRED={"CH4","H2","O2","N2","H2O","CO","CO2","NO","NO2","OH","HO2"}
MEASURES=("exit_T_K","exit_CO_mol_per_kg_primary","exit_NO_mol_per_kg_primary","exit_NO2_mol_per_kg_primary","exit_NOx_mol_per_kg_primary")

def preflight(mech):
    g=ct.Solution(str(mech))
    missing=REQUIRED-set(g.species_names)
    if missing:raise ValueError(f"Missing required species: {sorted(missing)}")
    if g.thermo_model!="ideal-gas":raise ValueError("Ideal gas mechanism required")
    return dict(mechanism_source=g.source,phase=g.name,n_species=g.n_species,n_reactions=g.n_reactions,min_thermo_K=g.min_temp,max_thermo_K=g.max_temp)

def primary_for(mech,h2,phi,p_bar,T_in_K=700.,psr_ms=2.,pfr_ms=10.,*,return_stages=False):
    """Same actual-inventory PSR and adiabatic PFR; fresh state per mechanism."""
    if not all(math.isfinite(x) and x>0 for x in (phi,p_bar,T_in_K,psr_ms,pfr_ms)):raise ValueError("Invalid primary inputs")
    u=make_unburnt(h2,phi,T_in_K,p_bar*1e5,mech=str(mech))
    hot=copy_state(u);hot.equilibrate("HP")
    eq_h=abs(hot.enthalpy_mass-u.enthalpy_mass)/max(abs(u.enthalpy_mass),1e5)
    inlet=ct.Reservoir(u,clone=False)
    g=copy_state(hot);r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False);r.volume=1e-4
    m0=float(r.mass);v0=float(r.volume);out=ct.Reservoir(copy_state(hot),clone=False)
    mdot=mass_flow_for_time(u.density,m0,v0,psr_ms*1e-3,"actual_inventory")
    mfc=ct.MassFlowController(inlet,r,mdot=mdot)
    pc=ct.PressureController(r,out,primary=mfc,K=1e-5)
    net=ct.ReactorNet([r]);net.advance_to_steady_state()
    psr=copy_state(r.phase)
    mass_err=abs(r.mass-m0)/m0
    flow_err=abs(pc.mass_flow_rate-mdot)/mdot
    tau=float(1000*r.mass/mdot)
    h_err=abs(psr.enthalpy_mass-u.enthalpy_mass)/max(abs(u.enthalpy_mass),1e5)
    elem_err=float(np.max(np.abs(element_vector(psr)-element_vector(u))))
    if max(eq_h,mass_err,flow_err,h_err,elem_err)>1e-5 or abs(tau-psr_ms)>1e-5*psr_ms:raise RuntimeError("Primary PSR closure failure")
    if psr.T<T_in_K+EXTINCTION_MARGIN_K:raise RuntimeError("Cold PSR state; cannot compare burning products")
    _,_,_,_,end=_pfr_trace(psr,pfr_ms*1e-3)
    end=copy_state(end)
    pfr_h=abs(end.enthalpy_mass-psr.enthalpy_mass)/max(abs(psr.enthalpy_mass),1e5)
    pfr_e=float(np.max(np.abs(element_vector(end)-element_vector(psr))))
    if max(pfr_h,pfr_e)>1e-5:raise RuntimeError("Primary PFR closure failure")
    info=dict(T_equilibrium_K=float(hot.T),T_psr_K=float(psr.T),T_primary_K=float(end.T),actual_psr_ms=tau,psr_mass_residual=mass_err,psr_flow_residual=flow_err,psr_enthalpy_residual=h_err,psr_element_residual=elem_err,pfr_enthalpy_residual=pfr_h,pfr_element_residual=pfr_e,equilibrium_enthalpy_residual=eq_h)
    info.update({"primary_"+k:v for k,v in pollutant_metrics(end,1.).items()})
    if return_stages:return end,info,copy_state(u),copy_state(psr)
    return end,info

def safe_ratio(numerator,denominator,floor=1e-12):
    """Return no ratio when the positive denominator is below declared floor."""
    if not all(math.isfinite(x) for x in (numerator,denominator,floor)) or floor<=0:raise ValueError("Invalid ratio input")
    return numerator/denominator if denominator>floor else float("nan")

def run_matched(primary,air,conductance,n=320):
    return study_case(primary,air,conductance,n_per_interval=n)
