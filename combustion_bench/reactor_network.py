"""Idealised PSR -> PFR network, NO and CO."""
import cantera as ct
import numpy as np
import pandas as pd
from .mixtures import make_unburnt,ppmvd_at_ref_o2,o2_dry_pct
EXTINCTION_MARGIN_K=300.
def _psr_steady_state(unburnt,tau_s,t_max_s=1.):
    burnt=ct.Solution(unburnt.source); burnt.TPX=unburnt.TPX; burnt.equilibrate("HP")
    inlet=ct.Reservoir(unburnt,clone=False)
    gas=ct.Solution(unburnt.source);gas.TPX=burnt.TPX
    reactor=ct.IdealGasConstPressureReactor(gas,energy="on",clone=False);reactor.volume=1e-4
    exhaust=ct.Reservoir(gas,clone=False)
    mdot=unburnt.density*reactor.volume/tau_s
    mfc=ct.MassFlowController(inlet,reactor,mdot=mdot)
    ct.PressureController(reactor,exhaust,primary=mfc,K=1e-5)
    net=ct.ReactorNet([reactor]);net.advance_to_steady_state()
    out=ct.Solution(unburnt.source);out.TPX=reactor.phase.TPX
    return out
def _pfr_trace(inlet_state,t_end_s,n_pts=400):
    gas=ct.Solution(inlet_state.source);gas.TPX=inlet_state.TPX
    r=ct.IdealGasConstPressureReactor(gas,energy="on",clone=False)
    net=ct.ReactorNet([r]);t=np.linspace(0.,t_end_s,n_pts)
    no,co,T=[],[],[]
    for ti in t:
        if ti>0:net.advance(ti)
        no.append(ppmvd_at_ref_o2(r.phase,"NO"));co.append(ppmvd_at_ref_o2(r.phase,"CO"));T.append(r.phase.T)
    return t,np.array(no),np.array(co),np.array(T),r.phase
def network_point(h2_vol_pct,phi,T_in_K=700.,p_bar=20.,tau_psr_s=2e-3,tau_pfr_s=10e-3):
    u=make_unburnt(h2_vol_pct,phi,T_in_K,p_bar*1e5)
    psr=_psr_steady_state(u,tau_psr_s)
    t,no,co,T,end=_pfr_trace(psr,tau_pfr_s)
    return dict(h2_vol_pct=h2_vol_pct,phi=phi,T_in_K=T_in_K,p_bar=p_bar,extinguished=bool(psr.T<T_in_K+EXTINCTION_MARGIN_K),tau_psr_ms=tau_psr_s*1e3,tau_pfr_ms=tau_pfr_s*1e3,T_psr_K=float(psr.T),T_exit_K=float(T[-1]),o2_dry_pct=float(o2_dry_pct(end)),no_psr_ppmvd15=ppmvd_at_ref_o2(psr,"NO"),co_psr_ppmvd15=ppmvd_at_ref_o2(psr,"CO"),no_exit_ppmvd15=float(no[-1]),co_exit_ppmvd15=float(co[-1]))
def network_sweep(h2_vol_pct=(0,10,20,30),phi=np.arange(.40,.601,.025),tau_pfr_ms=(5.,10.,20.),**kw):
    return pd.DataFrame([network_point(float(h),float(p),tau_pfr_s=t*1e-3,**kw) for h in h2_vol_pct for p in phi for t in tau_pfr_ms])
def lean_blowout_phi(h2_vol_pct,tau_psr_s=2e-3,T_in_K=700.,p_bar=20.,lo=.25,hi=.55,tol=1e-3):
    def burns(phi):
        u=make_unburnt(h2_vol_pct,phi,T_in_K,p_bar*1e5)
        return _psr_steady_state(u,tau_psr_s).T>=T_in_K+EXTINCTION_MARGIN_K
    if not burns(hi):raise RuntimeError("PSR does not burn at upper bound")
    if burns(lo):return lo
    while hi-lo>tol:
        mid=.5*(lo+hi)
        if burns(mid):hi=mid
        else:lo=mid
    return .5*(lo+hi)
def blowout_sweep(h2_vol_pct=(0,10,20,30),tau_psr_ms=(1.,2.,5.),**kw):
    return pd.DataFrame([dict(h2_vol_pct=h,tau_psr_ms=t,phi_lean_blowout=lean_blowout_phi(float(h),t*1e-3,**kw)) for t in tau_psr_ms for h in h2_vol_pct])
