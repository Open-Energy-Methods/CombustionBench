"""Separate v0.2 audit of nominal vs actual mass residence time.

Legacy initial volume and mass flow are reproduced. The comparison mode
sets constant inlet flow from the initial *hot* reactor mass and requested
actual residence time. At constant pressure, the pressure controller's
flow equals inlet flow; the mass inventory should remain constant. Verify
this rather than assuming final density times initial volume.
"""
import math
import cantera as ct
import numpy as np
from .mixtures import make_unburnt, ppmvd_at_ref_o2
from .reactor_network import _pfr_trace, EXTINCTION_MARGIN_K

def mass_flow_for_time(inlet_density, initial_mass, initial_volume, tau_s, basis):
    if not all(math.isfinite(x) and x>0 for x in (inlet_density,initial_mass,initial_volume,tau_s)):
        raise ValueError("Positive finite mass, density, volume and residence time required")
    if basis=="nominal_inlet": return inlet_density*initial_volume/tau_s
    if basis=="actual_inventory": return initial_mass/tau_s
    raise ValueError("Unknown residence-time basis")

def psr_audit(h2_vol_pct, phi, tau_ms, basis, T_in_K=700., p_bar=20.):
    u=make_unburnt(h2_vol_pct,phi,T_in_K,p_bar*1e5)
    hot=ct.Solution(u.source);hot.TPX=u.TPX;hot.equilibrate("HP")
    inlet=ct.Reservoir(u,clone=False)
    g=ct.Solution(u.source);g.TPX=hot.TPX
    r=ct.IdealGasConstPressureReactor(g,energy="on",clone=False);r.volume=1e-4
    m0=float(r.mass);v0=float(r.volume)
    exhaust=ct.Reservoir(g,clone=False)
    mdot=mass_flow_for_time(u.density,m0,v0,tau_ms*1e-3,basis)
    mfc=ct.MassFlowController(inlet,r,mdot=mdot)
    pc=ct.PressureController(r,exhaust,primary=mfc,K=1e-5)
    net=ct.ReactorNet([r]);net.advance_to_steady_state()
    m=float(r.mass);v=float(r.volume);q=float(pc.mass_flow_rate)
    if not all(math.isfinite(x) and x>0 for x in (m,v,q)):raise RuntimeError("Invalid steady inventory")
    state=ct.Solution(u.source);state.TPX=r.phase.TPX
    actual_ms=1e3*m/mdot
    nominal_ms=1e3*u.density*v0/mdot
    mass_drift=(m-m0)/m0
    flow_imbalance=(q-mdot)/mdot
    enthalpy_error=(state.enthalpy_mass-u.enthalpy_mass)/max(abs(u.enthalpy_mass),1e5)
    if max(abs(mass_drift),abs(flow_imbalance),abs(enthalpy_error))>1e-5:raise RuntimeError("PSR closure failure")
    if basis=="actual_inventory" and not np.isclose(actual_ms,tau_ms,rtol=1e-5):raise RuntimeError("Actual residence target missed")
    return state,dict(h2_vol_pct=h2_vol_pct,phi=phi,p_bar=p_bar,T_in_K=T_in_K,basis=basis,requested_ms=tau_ms,nominal_inlet_ms=nominal_ms,actual_inventory_ms=actual_ms,actual_to_nominal=actual_ms/nominal_ms,inlet_density_kg_m3=float(u.density),initial_hot_density_kg_m3=float(hot.density),initial_mass_kg=m0,final_mass_kg=m,initial_volume_m3=v0,final_volume_m3=v,mdot_in_kg_s=mdot,mdot_out_kg_s=q,mass_drift_fraction=mass_drift,flow_imbalance_fraction=flow_imbalance,enthalpy_error_scaled=enthalpy_error,T_psr_K=float(state.T),extinguished=bool(state.T<T_in_K+EXTINCTION_MARGIN_K))

def audit_network_point(h2,phi,tau_ms,basis,p_bar=20.,T_in_K=700.,pfr_ms=10.):
    psr,row=psr_audit(h2,phi,tau_ms,basis,T_in_K,p_bar)
    _,no,co,T,_=_pfr_trace(psr,pfr_ms*1e-3)
    return dict(**row,pfr_ms=pfr_ms,T_exit_K=float(T[-1]),no_exit_ppmvd15=float(no[-1]),co_exit_ppmvd15=float(co[-1]))

def extinction_bracket(h2,tau_ms,basis,p_bar=20.,T_in_K=700.,lo=.20,hi=.65,tol=1e-3):
    def evaluate(phi):return psr_audit(h2,phi,tau_ms,basis,T_in_K,p_bar)[1]
    a,b=evaluate(lo),evaluate(hi)
    if not a["extinguished"] or b["extinguished"]:raise RuntimeError("Extinction bracket invalid")
    while hi-lo>tol:
        mid=(lo+hi)/2;c=evaluate(mid)
        if c["extinguished"]:lo,a=mid,c
        else:hi,b=mid,c
    return dict(h2_vol_pct=h2,basis=basis,requested_ms=tau_ms,p_bar=p_bar,phi_cold=lo,phi_hot=hi,phi_mid=(lo+hi)/2,bracket_width=hi-lo,actual_ms_cold=a["actual_inventory_ms"],actual_ms_hot=b["actual_inventory_ms"],T_cold_K=a["T_psr_K"],T_hot_K=b["T_psr_K"])
